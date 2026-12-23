// Written for solidcorex. Apache-2.0.
//! NURBS surfaces as plain data: validated construction and the stored form.
//!
//! The pin's `nurbs::srf_basic::Surface` checks almost nothing when built (`Surface::new`
//! refuses only empty or ragged nets and mixed rationality) and leaves the rest to
//! `is_valid`. Here the only constructors check everything once, so a surface that exists
//! is valid, and nothing later checks it again.

use core::fmt;
use std::borrow::Cow;
use std::sync::{Arc, OnceLock};

use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_nurbs::{Approach, KnotVector};

use crate::enclose::Middles;
use crate::hull::Kept;
use crate::patch_tree::PatchTree;
use crate::{Net, NetCause, NurbsSurfaceError, Result, WeightCause};

/// A parameter direction of a surface: `U` along the rows of its net, `V` along the
/// columns.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ParamAxis {
    /// The first parameter; a [`Net`]'s row index.
    U,
    /// The second parameter; a [`Net`]'s column index.
    V,
}

impl ParamAxis {
    /// The other direction.
    #[must_use]
    pub const fn opposite(self) -> Self {
        match self {
            Self::U => Self::V,
            Self::V => Self::U,
        }
    }
}

impl fmt::Display for ParamAxis {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::U => "u",
            Self::V => "v",
        })
    }
}

/// A side of a surface's parameter rectangle: the boundary curve `u = u_min`, `u = u_max`,
/// `v = v_min` or `v = v_max` (the pin's `crv_basic::Boundary`: `Left`, `Right`, `Bottom`,
/// `Top`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Boundary {
    /// `u = u_min`, running along v (the pin's `Left`).
    UMin,
    /// `u = u_max`, running along v (`Right`).
    UMax,
    /// `v = v_min`, running along u (`Bottom`).
    VMin,
    /// `v = v_max`, running along u (`Top`).
    VMax,
}

impl Boundary {
    /// Every side, in a fixed order.
    pub const ALL: [Self; 4] = [Self::UMin, Self::UMax, Self::VMin, Self::VMax];

    /// The direction the side runs along (v for the `u` sides).
    #[must_use]
    pub const fn along(self) -> ParamAxis {
        match self {
            Self::UMin | Self::UMax => ParamAxis::V,
            Self::VMin | Self::VMax => ParamAxis::U,
        }
    }

    /// The side opposite.
    #[must_use]
    pub const fn opposite(self) -> Self {
        match self {
            Self::UMin => Self::UMax,
            Self::UMax => Self::UMin,
            Self::VMin => Self::VMax,
            Self::VMax => Self::VMin,
        }
    }
}

impl fmt::Display for Boundary {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::UMin => "u min",
            Self::UMax => "u max",
            Self::VMin => "v min",
            Self::VMax => "v max",
        })
    }
}

/// A tensor-product NURBS surface in `D` dimensions: a [`KnotVector`] per direction, of
/// degrees `p` (u) and `q` (v), a net of `(m_u - p) × (m_v - q)` control points, and for a
/// rational surface one positive weight per point.
///
/// Built only by [`NurbsSurface::new`] or [`NurbsSurface::from_homogeneous`], which check
/// that no interior knot of either direction repeats more than its degree (the surface is
/// C0, as every `scx-nurbs` curve), the net's shape against the knots, that every
/// coordinate is finite and that every weight is positive and finite. The degree cap and
/// the knots' own checks are [`KnotVector::new`]'s. Unclamped knots are allowed, as for
/// curves.
///
/// A rational surface keeps both its points `P` and its homogeneous points `w P`, as
/// `scx-nurbs` curves do.
#[derive(Clone)]
pub struct NurbsSurface<const D: usize> {
    u: KnotVector,
    v: KnotVector,
    /// The control points `P[i][j]`, row `i` along v.
    points: Net<[f64; D]>,
    rational: Option<Rational<D>>,
    /// The period of each direction (u, v) the surface repeats in: the domain's length,
    /// where [`NurbsSurface::with_period`] proved the surface closed across its ends. Every
    /// evaluation takes a parameter outside the domain into it by whole periods.
    period: [Option<f64>; 2],
    /// The patch tree, built on first use ([`NurbsSurface::patch_tree`]); a clone shares it.
    patch_tree: OnceLock<Arc<PatchTree<D>>>,
    /// The certified hulls of the Bézier patches, built on first use
    /// ([`NurbsSurface::hulls`], a surface in three dimensions); a clone shares them.
    hulls: OnceLock<Option<Arc<Kept>>>,
    /// The homogeneous partials at the middles of the boxes enclosed, by piece and middle
    /// ([`Middles`]), made on first use; a clone shares them.
    middles: OnceLock<Arc<Middles<D>>>,
    /// Whether each natural side is one point to rounding
    /// ([`NurbsSurface::boundary_collapsed`] at reach 0), by [`Boundary::ALL`]'s order, kept
    /// at its first ask; a clone copies them.
    pole_sides: [OnceLock<bool>; 4],
    /// The canal surface the net was proved on ([`NurbsSurface::with_proved_canal`], a net
    /// opened from a pin record's exact round), read only by its offset; every new surface
    /// is built without one, and a clone shares it.
    canal: Option<Arc<crate::canal::Canal>>,
    /// The surface this one is outside its domain the ruled run-on of
    /// ([`NurbsSurface::extended_over`] by [`crate::SideContinuity::Ruled`]), read only by
    /// [`NurbsSurface::steps`]; every other new surface is built without one, and a clone
    /// shares it.
    ruled_from: Option<Arc<RuledFrom<D>>>,
}

/// How a surface was run on ruled ([`NurbsSurface::extended_over`]), in one call or in several:
/// one surface and a list of knots however many, never a chain of the surfaces between.
pub(crate) struct RuledFrom<const D: usize> {
    /// The surface the first of them ran on from, itself no run-on.
    pub(crate) own: Arc<NurbsSurface<D>>,
    /// The knots along u and along v where a strip was set on at a slope of the weights other
    /// than the one there ([`NurbsSurface::extended_over`] sets on several for a long way), of
    /// every call: at most one for each strip of the net.
    pub(crate) kinks: [Vec<f64>; 2],
}

/// A knot line of one direction as a range reads it ([`NurbsSurface::knot_lines`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct KnotLine {
    /// Where the line lies, on the copy the range is on.
    pub at: f64,
    /// The knot it is a copy of, on the net's own knots (the domain's end for the place one
    /// copy meets the next).
    pub own: f64,
    /// The knot's multiplicity.
    pub times: usize,
}

impl<const D: usize> PartialEq for NurbsSurface<D> {
    fn eq(&self, other: &Self) -> bool {
        self.u == other.u
            && self.v == other.v
            && self.points == other.points
            && self.rational == other.rational
            && self.period == other.period
    }
}

// The patch tree, the hulls and the middles are caches: the surface prints as it did before
// it had them.
#[expect(
    clippy::missing_fields_in_debug,
    reason = "the patch tree, the hulls, the middles and the pole sides are caches, the canal a proof about the net, and the surface run on from how the net was made, not the surface"
)]
impl<const D: usize> fmt::Debug for NurbsSurface<D> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("NurbsSurface")
            .field("u", &self.u)
            .field("v", &self.v)
            .field("points", &self.points)
            .field("rational", &self.rational)
            .field("period", &self.period)
            .finish()
    }
}

/// The weights of a rational surface, and its homogeneous points `w P`, each the shape of
/// the control net.
#[derive(Debug, Clone, PartialEq)]
struct Rational<const D: usize> {
    weights: Net<f64>,
    weighted: Net<[f64; D]>,
}

/// Whether `q` is `w p` exactly. The residual of a product is itself exact only clear of
/// underflow, so a smaller product that is not zero by a zero factor is not shown to be.
fn exact_product(w: f64, p: f64, q: f64) -> bool {
    if p == 0.0 || w == 1.0 {
        return q == p;
    }
    let (product, rest) = scx_num::eft::two_prod(w, p);
    product == q && rest == 0.0 && product.abs() > 1e-250 && product.is_finite()
}

impl<const D: usize> NurbsSurface<D> {
    /// The surface with control points `points` on the knots `u` (rows) and `v` (columns);
    /// rational with `weights`, a net of the same shape.
    pub fn new(
        u: KnotVector,
        v: KnotVector,
        points: Net<[f64; D]>,
        weights: Option<Net<f64>>,
    ) -> Result<Self> {
        check_knots(&u, &v)?;
        check_net(&u, &v, &points, |row, col| NetCause::NotFinite { row, col })?;
        let rational = match weights {
            None => None,
            Some(weights) => {
                check_weights(&weights, &points)?;
                let weighted = points.zip_map(&weights, |p, &w| p.map(|x| x * w));
                check_finite(&weighted, |row, col| NetCause::WeightedNotFinite {
                    row,
                    col,
                })?;
                Some(Rational { weights, weighted })
            }
        };
        Ok(Self {
            u,
            v,
            points,
            rational,
            period: [None; 2],
            patch_tree: OnceLock::new(),
            hulls: OnceLock::new(),
            middles: OnceLock::new(),
            pole_sides: Default::default(),
            canal: None,
            ruled_from: None,
        })
    }

    /// The rational surface with homogeneous control points `(weighted[i][j],
    /// weights[i][j])`, that is `P[i][j] = weighted[i][j] / weights[i][j]`.
    pub fn from_homogeneous(
        u: KnotVector,
        v: KnotVector,
        weighted: Net<[f64; D]>,
        weights: Net<f64>,
    ) -> Result<Self> {
        check_knots(&u, &v)?;
        check_net(&u, &v, &weighted, |row, col| NetCause::WeightedNotFinite {
            row,
            col,
        })?;
        check_weights(&weights, &weighted)?;
        let points = weighted.zip_map(&weights, |p, &w| p.map(|x| x / w));
        check_finite(&points, |row, col| NetCause::NotFinite { row, col })?;
        Ok(Self {
            u,
            v,
            points,
            rational: Some(Rational { weights, weighted }),
            period: [None; 2],
            patch_tree: OnceLock::new(),
            hulls: OnceLock::new(),
            middles: OnceLock::new(),
            pole_sides: Default::default(),
            canal: None,
            ruled_from: None,
        })
    }

    /// The surface from parts an edit built from a valid surface, which satisfy every check
    /// of [`Self::new`] by construction: nothing is checked again. `rational` is the weights
    /// and the homogeneous points `w P`, each the shape of `points`.
    pub(crate) fn from_valid_parts(
        u: KnotVector,
        v: KnotVector,
        points: Net<[f64; D]>,
        rational: Option<(Net<f64>, Net<[f64; D]>)>,
    ) -> Self {
        Self {
            u,
            v,
            points,
            rational: rational.map(|(weights, weighted)| Rational { weights, weighted }),
            period: [None; 2],
            patch_tree: OnceLock::new(),
            hulls: OnceLock::new(),
            middles: OnceLock::new(),
            pole_sides: Default::default(),
            canal: None,
            ruled_from: None,
        }
    }

    /// This surface with its homogeneous points `(w P, w)` multiplied by `2^exp`: the same
    /// surface, its points, knots and periods as they are (row PF5638: a restriction run in
    /// the normal range). A polynomial surface is returned as it is; `None` where a weight or
    /// homogeneous coordinate does not scale exactly both ways (past the range, or into the
    /// subnormal range, or `exp` is `i64::MIN`).
    #[must_use]
    pub fn with_weights_scaled(&self, exp: i64) -> Option<Self> {
        use scx_num::rational::scale_by_pow2;
        let Some(r) = &self.rational else {
            return Some(self.clone());
        };
        // `-i64::MIN` overflows; no such scale is exact anyway
        let back = exp.checked_neg()?;
        let exact = |x: f64| {
            let y = scale_by_pow2(x, exp);
            (y.is_finite() && scale_by_pow2(y, back) == x).then_some(y)
        };
        let mut fine = true;
        let mut scale = |x: f64| {
            exact(x).unwrap_or_else(|| {
                fine = false;
                x
            })
        };
        let weights = r.weights.map(|&x| scale(x));
        let weighted = r.weighted.map(|p| p.map(&mut scale));
        fine.then(|| {
            Self::from_valid_parts(
                self.u.clone(),
                self.v.clone(),
                self.points.clone(),
                Some((weights, weighted)),
            )
            .with_periods_of(self.period)
        })
    }

    /// The surface this one runs on from, ruled past its domain, and its strips' joints.
    /// Where this one was run on from a run-on, the first's: that surface and all the joints.
    pub(crate) fn ruled_from(&self) -> Option<&RuledFrom<D>> {
        self.ruled_from.as_deref()
    }

    /// Keeps that this surface is `before` run on ruled past its domain, its strips kinking at
    /// `kinks`: what `before` keeps itself with those added, or `before` where it is no run-on.
    pub(crate) fn set_run_on(&mut self, before: &Self, kinks: [Vec<f64>; 2]) {
        let from = match before.ruled_from() {
            None => RuledFrom {
                own: Arc::new(before.clone()),
                kinks,
            },
            Some(first) => {
                let mut all = first.kinks.clone();
                for (all, new) in all.iter_mut().zip(kinks) {
                    all.extend(new);
                }
                RuledFrom {
                    own: Arc::clone(&first.own),
                    kinks: all,
                }
            }
        };
        self.ruled_from = Some(Arc::new(from));
    }

    /// The proved canal ([`NurbsSurface::canal`]).
    pub(crate) fn canal_cell(&self) -> Option<&crate::canal::Canal> {
        self.canal.as_deref()
    }

    /// Keeps `canal`, proved on this net ([`NurbsSurface::with_proved_canal`]).
    pub(crate) fn set_canal(&mut self, canal: crate::canal::Canal) {
        self.canal = Some(Arc::new(canal));
    }

    /// The cell of the surface's patch tree ([`NurbsSurface::patch_tree`]).
    pub(crate) const fn patch_tree_cell(&self) -> &OnceLock<Arc<PatchTree<D>>> {
        &self.patch_tree
    }

    /// The surface's memo of the homogeneous partials at the middles of the boxes enclosed
    /// ([`Middles`]), made on first use.
    pub(crate) fn middles(&self) -> &Middles<D> {
        self.middles.get_or_init(Arc::default)
    }

    /// The cell of the kept answer of [`NurbsSurface::boundary_collapsed`] at reach 0 on `side`.
    pub(crate) fn pole_side_cell(&self, side: Boundary) -> Option<&OnceLock<bool>> {
        let k = Boundary::ALL.iter().position(|&b| b == side)?;
        self.pole_sides.get(k)
    }

    /// The cell of the surface's hulls ([`NurbsSurface::hulls`]).
    pub(crate) const fn hulls_cell(&self) -> &OnceLock<Option<Arc<Kept>>> {
        &self.hulls
    }

    /// The knot vector of a direction.
    #[must_use]
    pub const fn knot_vector(&self, axis: ParamAxis) -> &KnotVector {
        match axis {
            ParamAxis::U => &self.u,
            ParamAxis::V => &self.v,
        }
    }

    /// The knots of a direction.
    #[must_use]
    pub fn knots(&self, axis: ParamAxis) -> &[f64] {
        self.knot_vector(axis).knots()
    }

    /// The degree of a direction (`p` for u, `q` for v).
    #[must_use]
    pub const fn degree(&self, axis: ParamAxis) -> usize {
        self.knot_vector(axis).degree()
    }

    /// The domain `[U[p], U[m_u - p]] × [V[q], V[m_v - q]]`, u along x.
    #[must_use]
    pub fn domain(&self) -> Extent2d {
        Extent2d::from_intervals(self.u.domain(), self.v.domain())
    }

    /// The period of `axis`: the domain's length where the surface repeats along it
    /// ([`NurbsSurface::with_period`]), `None` where it does not.
    #[must_use]
    pub const fn period(&self, axis: ParamAxis) -> Option<f64> {
        match axis {
            ParamAxis::U => self.period[0],
            ParamAxis::V => self.period[1],
        }
    }

    /// The surface with the periods `[u, v]` of the one it is an image of: the same parameters,
    /// or the same up to a sign or an exchange. A curve on it may run on past the domain's end
    /// as on that one, so the period goes with the parameters and is not proved again.
    pub(crate) const fn with_periods_of(mut self, [u, v]: [Option<f64>; 2]) -> Self {
        self.period = [u, v];
        self
    }

    /// The surface without a period in u (`[0]`) or v (`[1]`) where `open` says so: the same
    /// points over the domain, which then ends there ([`ParamDomain::Bounded`]).
    #[must_use]
    pub fn opened(mut self, open: [bool; 2]) -> Self {
        for (p, open) in self.period.iter_mut().zip(open) {
            if open {
                *p = None;
            }
        }
        self
    }

    /// The periods in u and v ([`NurbsSurface::period`]).
    pub(crate) const fn periods(&self) -> [Option<f64>; 2] {
        self.period
    }

    /// Records the period of `axis` ([`NurbsSurface::with_period`], which proves it).
    pub(crate) fn set_period(&mut self, axis: ParamAxis, period: f64) {
        let k = match axis {
            ParamAxis::U => 0,
            ParamAxis::V => 1,
        };
        if let Some(slot) = self.period.get_mut(k) {
            *slot = Some(period);
        }
    }

    /// The parameter domain of `axis`: [`ParamDomain::Periodic`] from the domain's start
    /// where the surface repeats along it, else [`ParamDomain::Bounded`] by its knots.
    #[must_use]
    pub fn param_domain(&self, axis: ParamAxis) -> ParamDomain {
        let d = self.knot_vector(axis).domain();
        self.period(axis)
            .and_then(|p| ParamDomain::periodic(p, d.min()))
            .unwrap_or(ParamDomain::Bounded(d))
    }

    /// `t` on `side` taken into the domain of `axis` by whole periods where the surface
    /// repeats along it: a parameter inside the domain is kept, and one on an end
    /// approached from outside is read at the other end from inside, so the piece the side
    /// picks is the one the period continues with. Elsewhere `(t, side)` as given.
    #[inline]
    #[must_use]
    pub fn home(&self, axis: ParamAxis, t: f64, side: Approach) -> (f64, Approach) {
        match self.period(axis) {
            None => (t, side),
            Some(p) => self.home_by(axis, p, t, side),
        }
    }

    /// [`NurbsSurface::home`] along an `axis` with period `p`, out of line: a surface
    /// without a period pays only the check above in each basis lookup.
    #[inline(never)]
    fn home_by(&self, axis: ParamAxis, p: f64, t: f64, side: Approach) -> (f64, Approach) {
        let (a, b) = self.knot_vector(axis).ends();
        if a < t && t < b {
            return (t, side);
        }
        match side {
            Approach::Below if t == a => return (b, side),
            Approach::Above if t == b => return (a, side),
            _ if t == a || t == b || !t.is_finite() => return (t, side),
            _ => {}
        }
        let x = a + (t - a).rem_euclid(p);
        // A remainder that rounds to the period lands on the end the side reads from.
        let x = match side {
            Approach::Above if x >= b => a,
            Approach::Below if x <= a => b,
            _ => x.clamp(a, b),
        };
        (x, side)
    }

    /// The distinct knots of `axis` strictly inside `(lo, hi)`, lowest first, as a range on
    /// any copy of the surface reads them (PF826). Without a period, the knot vector's own
    /// breakpoints. Along a direction with a period, each copy's too, a whole number of
    /// periods from the net's own: the inner knots of every copy the range meets, and each
    /// place one copy meets the next (the domain's end, which a closed net need not cross
    /// smoothly). The two ends of the net's own copy are given as its knots, bit for bit.
    ///
    /// The range is a face's or a box's, a few periods at most: the iterator walks every
    /// copy from `lo`'s to `hi`'s.
    pub fn knot_lines(
        &self,
        axis: ParamAxis,
        lo: f64,
        hi: f64,
    ) -> impl Iterator<Item = KnotLine> + '_ {
        let kv = self.knot_vector(axis);
        let (a, b) = kv.ends();
        let period = self
            .period(axis)
            .filter(|p| *p > 0.0 && lo.is_finite() && hi.is_finite());
        // Each end's copy as `ParamDomain::turns` finds it: the quotient's own floor is a copy
        // off where it rounds across a whole number, and the cut just above `lo` was missed.
        let domain = self.param_domain(axis);
        let (first, last) = match (period, domain.turns(lo), domain.turns(hi)) {
            (Some(_), Some(first), Some(last)) => (first, last),
            _ => (0.0, 0.0),
        };
        let copies = core::iter::successors(Some(first), move |&m| (m < last).then_some(m + 1.0));
        copies.flat_map(move |m| {
            kv.breakpoints().filter_map(move |(own, times)| {
                let at = match period {
                    None => own,
                    // A copy's start is the one below's end, listed there.
                    Some(_) if own == a => return None,
                    Some(_) if m == 0.0 => own,
                    Some(_) if own == b && m == -1.0 => a,
                    Some(p) if own == b => a + (m + 1.0) * p,
                    Some(p) => own + m * p,
                };
                (lo < at && at < hi).then_some(KnotLine { at, own, times })
            })
        })
    }

    /// The control points `P[i][j]`.
    #[must_use]
    pub const fn points(&self) -> &Net<[f64; D]> {
        &self.points
    }

    /// The weights of a rational surface.
    #[must_use]
    pub fn weights(&self) -> Option<&Net<f64>> {
        self.rational.as_ref().map(|r| &r.weights)
    }

    /// The homogeneous points `w P` of a rational surface.
    #[must_use]
    pub fn weighted_points(&self) -> Option<&Net<[f64; D]>> {
        self.rational.as_ref().map(|r| &r.weighted)
    }

    /// The same surface with its weights multiplied by the power of two that brings the
    /// largest into `[1, 2)` ([`scx_nurbs::weights_near_one`]), on the same knots and periods:
    /// the surface itself where they are already so (or it is not rational); `None` where the
    /// scaling is not exact.
    #[must_use]
    pub fn weights_near_one(&self) -> Option<Cow<'_, Self>> {
        let Some(weights) = self.weights() else {
            return Some(Cow::Borrowed(self));
        };
        match scx_nurbs::weights_near_one(weights.points())? {
            Cow::Borrowed(_) => Some(Cow::Borrowed(self)),
            Cow::Owned(scaled) => {
                let mut it = scaled.into_iter();
                let weights = weights.map(|_| it.next().unwrap_or(f64::NAN));
                Self::new(
                    self.u.clone(),
                    self.v.clone(),
                    self.points.clone(),
                    Some(weights),
                )
                .ok()
                .map(|n| Cow::Owned(n.with_periods_of(self.period)))
            }
        }
    }

    /// The control points as a polynomial net where every weight is one number, on the same
    /// knots and periods, with a certified bound of its distance from this surface at the same
    /// parameters. `None` where the weights differ; a polynomial surface is itself, at 0.
    ///
    /// The common weight cancels algebraically, but the surface is made of the stored products
    /// `w P`, which are rounded ([`NurbsSurface::weighted_points`]): its point is the average, by
    /// the basis, of `(w P) / w`, so it lies within the largest distance of one of those from its
    /// `P` (row PF7071: at a weight of `2^-1060` the products keep a few bits).
    #[must_use]
    pub fn as_polynomial(&self) -> Option<(Cow<'_, Self>, f64)> {
        let Some(Rational { weights, weighted }) = &self.rational else {
            return Some((Cow::Borrowed(self), 0.0));
        };
        let w = weights.points();
        let &first = w.first()?;
        let at = |x: f64| Ivl::new(x, x);
        let by = at(first);
        let apart = |(q, p): (&[f64; D], &[f64; D])| {
            let sum = q
                .iter()
                .zip(p)
                .fold(at(0.0), |s, (&q, &p)| s + (at(q) / by - at(p)).square());
            let d = sum.sqrt().hi;
            if d.is_nan() { f64::INFINITY } else { d }
        };
        w.iter().all(|&x| x == first).then(|| {
            // an exact product is no distance apart (a weight of 1, or a power of two)
            let exact = |q: &[f64; D], p: &[f64; D]| {
                (q.iter().zip(p)).all(|(&q, &p)| exact_product(first, p, q))
            };
            let gap = (weighted.points().iter().zip(self.points.points()))
                .filter(|(q, p)| !exact(q, p))
                .map(apart)
                .fold(0.0, f64::max);
            let net = Cow::Owned(Self {
                u: self.u.clone(),
                v: self.v.clone(),
                points: self.points.clone(),
                rational: None,
                period: self.period,
                patch_tree: OnceLock::new(),
                hulls: OnceLock::new(),
                middles: OnceLock::new(),
                pole_sides: Default::default(),
                canal: None,
                ruled_from: None,
            });
            (net, gap)
        })
    }

    /// The same surface with the control points `points` (a net of the same shape), on the
    /// same knots and, for a rational surface, the same weights: a control-point edit. Every
    /// check of [`Self::new`] runs on the new points.
    ///
    /// A point equal to the one it replaces keeps its homogeneous point `w P` bit for bit, so
    /// the surface is unchanged wherever only such points reach. Made again from `P` and `w`
    /// it could differ by a rounding: `(1.5 / 0.71) * 0.71 > 1.5` in `f64`.
    pub fn with_points(&self, points: Net<[f64; D]>) -> Result<Self> {
        check_net(&self.u, &self.v, &points, |row, col| NetCause::NotFinite {
            row,
            col,
        })?;
        let rational = match &self.rational {
            None => None,
            Some(Rational { weights, weighted }) => {
                let weighted = points
                    .zip_map(&self.points, |p, was| (p != was).then_some(*p))
                    .zip_map(weights, |moved, &w| moved.map(|p| p.map(|x| x * w)))
                    .zip_map(weighted, |moved, &kept| moved.unwrap_or(kept));
                check_finite(&weighted, |row, col| NetCause::WeightedNotFinite {
                    row,
                    col,
                })?;
                Some((weights.clone(), weighted))
            }
        };
        Ok(Self::from_valid_parts(
            self.u.clone(),
            self.v.clone(),
            points,
            rational,
        ))
    }

    /// Whether the surface has weights.
    #[must_use]
    pub const fn is_rational(&self) -> bool {
        self.rational.is_some()
    }
}

/// Each direction's knots are continuous inside the domain.
fn check_knots(u: &KnotVector, v: &KnotVector) -> Result<()> {
    for (axis, knots) in [(ParamAxis::U, u), (ParamAxis::V, v)] {
        knots
            .check_continuous()
            .map_err(|cause| NurbsSurfaceError::BadKnots { axis, cause })?;
    }
    Ok(())
}

/// The net has the shape the knots need, and every coordinate is finite (`not_finite`
/// names the cause).
fn check_net<const D: usize>(
    u: &KnotVector,
    v: &KnotVector,
    net: &Net<[f64; D]>,
    not_finite: fn(usize, usize) -> NetCause,
) -> Result<()> {
    for (axis, count, expected) in [
        (ParamAxis::U, net.nrows(), u.point_count()),
        (ParamAxis::V, net.ncols(), v.point_count()),
    ] {
        if count != expected {
            return Err(NurbsSurfaceError::BadNet(NetCause::Count {
                axis,
                count,
                expected,
            }));
        }
    }
    check_finite(net, not_finite)
}

fn check_finite<const D: usize>(
    net: &Net<[f64; D]>,
    not_finite: fn(usize, usize) -> NetCause,
) -> Result<()> {
    match net.find(|p| p.iter().any(|x| !x.is_finite())) {
        Some((row, col, _)) => Err(NurbsSurfaceError::BadNet(not_finite(row, col))),
        None => Ok(()),
    }
}

/// The weights have the net's shape and are positive and finite.
fn check_weights<P>(weights: &Net<f64>, net: &Net<P>) -> Result<()> {
    if !weights.same_shape(net) {
        return Err(NurbsSurfaceError::BadWeights(WeightCause::Shape {
            rows: weights.nrows(),
            cols: weights.ncols(),
            net_rows: net.nrows(),
            net_cols: net.ncols(),
        }));
    }
    match weights.find(|&w| !(w > 0.0 && w.is_finite())) {
        Some((row, col, &weight)) => Err(NurbsSurfaceError::BadWeights(WeightCause::NotPositive {
            row,
            col,
            weight,
        })),
        None => Ok(()),
    }
}

impl<const D: usize> fmt::Display for NurbsSurface<D> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let ((u0, u1), (v0, v1)) = (self.u.ends(), self.v.ends());
        write!(
            f,
            "{} surface of degrees {} × {} in {D} dimensions, {} × {} control points on \
             [{u0}, {u1}] × [{v0}, {v1}]",
            if self.is_rational() {
                "rational"
            } else {
                "polynomial"
            },
            self.u.degree(),
            self.v.degree(),
            self.points.nrows(),
            self.points.ncols(),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::hash::Rng;
    use scx_nurbs::NurbsError;
    use scx_testkit::data::SurfaceData;
    use scx_testkit::nurbs::Side;
    use scx_testkit::sample::{self, Knots, Spec, Weights};

    fn kv(p: usize, k: &[f64]) -> KnotVector {
        KnotVector::new(p, k.to_vec()).unwrap()
    }

    /// The first interior knot repeated `p + 1` times.
    fn break_of(p: usize, knots: &[f64]) -> Option<f64> {
        knots
            .iter()
            .copied()
            .filter(|&k| k > 0.0 && k < 1.0)
            .find(|&k| knots.iter().filter(|&&x| x == k).count() > p)
    }

    /// Random surfaces of every knot and weight kind, degrees 1..=4 and 9 in each direction.
    fn surfaces(seed: u64) -> Vec<SurfaceData<3>> {
        let mut rng = Rng::new(seed);
        let mut out = Vec::new();
        for (pu, pv) in [(1, 1), (1, 3), (2, 2), (3, 4), (9, 2)] {
            for knots in [Knots::Uniform, Knots::Clustered, Knots::Multiple] {
                for weights in [Weights::Unit, Weights::Moderate, Weights::NearZero] {
                    let spec = |degree| Spec {
                        degree,
                        count: degree + 3,
                        knots,
                    };
                    out.push(sample::surface(&mut rng, (spec(pu), spec(pv)), weights));
                }
            }
        }
        out
    }

    fn build(d: &SurfaceData<3>) -> Result<NurbsSurface<3>> {
        let u = kv(d.degrees.0, &d.knots_u);
        let v = kv(d.degrees.1, &d.knots_v);
        let (rows, cols) = (u.point_count(), v.point_count());
        let points = Net::new(rows, cols, d.points.clone())?;
        let weights = d
            .weights
            .clone()
            .map(|w| Net::new(rows, cols, w))
            .transpose()?;
        NurbsSurface::new(u, v, points, weights)
    }

    fn has_break(d: &SurfaceData<3>) -> bool {
        break_of(d.degrees.0, &d.knots_u).is_some() || break_of(d.degrees.1, &d.knots_v).is_some()
    }

    #[test]
    fn construction_keeps_the_data() {
        let mut built = 0;
        for d in surfaces(1).iter().filter(|d| !has_break(d)) {
            let s = build(d).unwrap();
            assert_eq!(s.knots(ParamAxis::U), d.knots_u.as_slice());
            assert_eq!(s.knots(ParamAxis::V), d.knots_v.as_slice());
            assert_eq!((s.degree(ParamAxis::U), s.degree(ParamAxis::V)), d.degrees);
            assert_eq!(s.points().points(), d.points.as_slice());
            assert_eq!(s.weights().map(Net::points), d.weights.as_deref());
            assert_eq!(s.is_rational(), d.weights.is_some());
            let dom = s.domain();
            assert_eq!(
                (dom.x_min(), dom.x_max(), dom.y_min(), dom.y_max()),
                (0.0, 1.0, 0.0, 1.0)
            );
            if let (Some(w), Some(wp)) = (s.weights(), s.weighted_points()) {
                for ((p, &w), q) in s.points().points().iter().zip(w.points()).zip(wp.points()) {
                    assert_eq!(*q, p.map(|x| x * w));
                }
                // From the homogeneous points back: the same weighted net and weights, and
                // points within one rounding of the originals.
                let h = NurbsSurface::from_homogeneous(
                    s.knot_vector(ParamAxis::U).clone(),
                    s.knot_vector(ParamAxis::V).clone(),
                    wp.clone(),
                    w.clone(),
                )
                .unwrap();
                assert_eq!(h.weighted_points(), Some(wp));
                assert_eq!(h.weights(), Some(w));
                for (a, b) in h.points().points().iter().zip(s.points().points()) {
                    for (x, y) in a.iter().zip(b) {
                        assert!((x - y).abs() <= 2.0 * f64::EPSILON * y.abs(), "{s}");
                    }
                }
            } else {
                assert!(s.weighted_points().is_none());
            }
            built += 1;
        }
        assert!(built > 20, "only {built} surfaces");
    }

    /// A knot of multiplicity `p + 1` inside either domain breaks the surface in two along
    /// a whole isoparametric line: both constructors refuse it. The truth: the exact
    /// surface's limits from either side of the knot differ.
    #[test]
    fn surfaces_with_a_break_are_refused() {
        let mut broken = 0;
        for d in (1..=3).flat_map(surfaces).filter(has_break) {
            let exact = d.exact().unwrap();
            let (axis, at) = match break_of(d.degrees.0, &d.knots_u) {
                Some(k) => (ParamAxis::U, k),
                None => (ParamAxis::V, break_of(d.degrees.1, &d.knots_v).unwrap()),
            };
            let differs = [0.0, 0.37, 1.0].iter().any(|&t| {
                let (below, above) = match axis {
                    ParamAxis::U => (
                        exact.point((at, t), (Side::Below, Side::Above)),
                        exact.point((at, t), (Side::Above, Side::Above)),
                    ),
                    ParamAxis::V => (
                        exact.point((t, at), (Side::Above, Side::Below)),
                        exact.point((t, at), (Side::Above, Side::Above)),
                    ),
                };
                below.unwrap().rounded != above.unwrap().rounded
            });
            assert!(differs, "{d:?} is continuous across {at}");
            let e = build(&d).unwrap_err();
            assert!(
                matches!(e, NurbsSurfaceError::BadKnots { axis: a, cause: NurbsError::Multiplicity { knot, .. } } if a == axis && knot == at),
                "{e:?}"
            );
            broken += 1;
        }
        assert!(broken > 10, "only {broken} surfaces with a break");
    }

    #[test]
    fn construction_checks() {
        let u = kv(1, &[0.0, 0.0, 1.0, 1.0]);
        let v = kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
        let net = |rows, cols| Net::new(rows, cols, vec![[0.5, 1.0]; rows * cols]).unwrap();
        let ok = NurbsSurface::new(u.clone(), v.clone(), net(2, 3), None).unwrap();
        assert_eq!(
            ok.to_string(),
            "polynomial surface of degrees 1 × 2 in 2 dimensions, 2 × 3 control points on \
             [0, 1] × [0, 1]"
        );
        let bad_net = |c| Err(NurbsSurfaceError::BadNet(c));
        let bad_w = |c| Err(NurbsSurfaceError::BadWeights(c));
        assert_eq!(
            NurbsSurface::new(u.clone(), v.clone(), net(3, 3), None),
            bad_net(NetCause::Count {
                axis: ParamAxis::U,
                count: 3,
                expected: 2
            })
        );
        assert_eq!(
            NurbsSurface::new(u.clone(), v.clone(), net(2, 2), None),
            bad_net(NetCause::Count {
                axis: ParamAxis::V,
                count: 2,
                expected: 3
            })
        );
        let mut pts = vec![[0.0, 0.0]; 6];
        pts[4] = [0.0, f64::NAN];
        let nan = Net::new(2, 3, pts).unwrap();
        assert_eq!(
            NurbsSurface::new(u.clone(), v.clone(), nan.clone(), None),
            bad_net(NetCause::NotFinite { row: 1, col: 1 })
        );
        assert_eq!(
            NurbsSurface::from_homogeneous(
                u.clone(),
                v.clone(),
                nan,
                Net::new(2, 3, vec![1.0; 6]).unwrap()
            ),
            bad_net(NetCause::WeightedNotFinite { row: 1, col: 1 })
        );
        let weights = |w: Vec<f64>| Some(Net::new(2, 3, w).unwrap());
        assert_eq!(
            NurbsSurface::new(
                u.clone(),
                v.clone(),
                net(2, 3),
                Some(Net::new(3, 2, vec![1.0; 6]).unwrap())
            ),
            bad_w(WeightCause::Shape {
                rows: 3,
                cols: 2,
                net_rows: 2,
                net_cols: 3
            })
        );
        for w in [0.0, -1.0, f64::NAN, f64::INFINITY, -0.0] {
            let mut ws = vec![1.0; 6];
            ws[5] = w;
            let e = NurbsSurface::new(u.clone(), v.clone(), net(2, 3), weights(ws)).unwrap_err();
            assert!(
                matches!(e, NurbsSurfaceError::BadWeights(WeightCause::NotPositive { row: 1, col: 2, weight }) if weight.to_bits() == w.to_bits()),
                "{e:?}"
            );
        }
        // Any positive finite weight is a surface: the pin's [1e-3, 100] is not a rule here.
        let tiny = weights(vec![1e-300, 1.0, 1e-4, 1e3, 1e300, 1.0]);
        let huge_points = Net::new(2, 3, vec![[1e10, 1.0]; 6]).unwrap();
        assert!(NurbsSurface::new(u.clone(), v.clone(), net(2, 3), tiny.clone()).is_ok());
        // w P overflows, or P = (w P) / w does.
        assert_eq!(
            NurbsSurface::new(u.clone(), v.clone(), huge_points.clone(), tiny.clone()),
            bad_net(NetCause::WeightedNotFinite { row: 1, col: 1 })
        );
        assert_eq!(
            NurbsSurface::from_homogeneous(u.clone(), v.clone(), huge_points, tiny.unwrap()),
            bad_net(NetCause::NotFinite { row: 0, col: 0 })
        );
        // Unclamped knots, and interior multiplicity p, are surfaces.
        let unclamped = kv(1, &[-1.0, 0.0, 1.0, 2.0]);
        let c0 = kv(2, &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]);
        assert!(NurbsSurface::new(unclamped, c0.clone(), net(2, 5), None).is_ok());
        // A break, in v.
        let broken = kv(2, &[0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0]);
        assert_eq!(
            NurbsSurface::new(u, broken, net(2, 6), None),
            Err(NurbsSurfaceError::BadKnots {
                axis: ParamAxis::V,
                cause: NurbsError::Multiplicity {
                    knot: 0.5,
                    multiplicity: 3,
                    max: 2
                }
            })
        );
    }

    /// The knot lines a range reads (PF826): a net without a period gives its own knots
    /// inside the range; a closed one gives every copy's inner knots and the places one copy
    /// meets the next, the net's own ends bit for bit.
    #[test]
    fn knot_lines_are_read_on_every_copy() {
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let ring = [[2.0, 0.0], [2.0, 3.0], [-2.0, 3.0], [-2.0, 0.0], [2.0, 0.0]];
        let points = ring
            .iter()
            .flat_map(|&[x, y]| [0.0, 1.0].map(|z| [x, y, z]))
            .collect();
        let open = NurbsSurface::new(u, v, Net::new(5, 2, points).unwrap(), None).unwrap();
        let closed = open.clone().with_period(ParamAxis::U).unwrap();
        let at = |s: &NurbsSurface<3>, lo: f64, hi: f64| -> Vec<(f64, f64)> {
            s.knot_lines(ParamAxis::U, lo, hi)
                .map(|k| (k.at, k.own))
                .collect()
        };
        // On the net's own copy, the same with or without the period.
        assert_eq!(at(&open, 0.5, 2.5), vec![(1.0, 1.0), (2.0, 2.0)]);
        assert_eq!(at(&closed, 0.5, 2.5), at(&open, 0.5, 2.5));
        assert_eq!(at(&closed, 0.0, 3.0), vec![(1.0, 1.0), (2.0, 2.0)]);
        // Without a period there is nothing past the knots.
        assert_eq!(at(&open, -2.5, -0.5), vec![]);
        // A copy below, across the start, across the end and two copies on.
        assert_eq!(at(&closed, -2.5, -0.5), vec![(-2.0, 1.0), (-1.0, 2.0)]);
        assert_eq!(
            at(&closed, -1.5, 1.5),
            vec![(-1.0, 2.0), (0.0, 3.0), (1.0, 1.0)]
        );
        assert_eq!(at(&closed, 2.5, 3.5), vec![(3.0, 3.0)]);
        assert_eq!(
            at(&closed, 5.5, 9.5),
            vec![(6.0, 3.0), (7.0, 1.0), (8.0, 2.0), (9.0, 3.0)]
        );
        // The multiplicity: an inner knot once, a copy's end its degree and one.
        let times: Vec<usize> = closed
            .knot_lines(ParamAxis::U, -1.5, 1.5)
            .map(|k| k.times)
            .collect();
        assert_eq!(times, vec![1, 3, 1]);
        assert_eq!(closed.knot_lines(ParamAxis::U, f64::NAN, 1.0).count(), 0);
    }
}
