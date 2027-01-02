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
    /// Whether the surface's two ends along u and along v were found the same to the bit when its
    /// period there was recorded ([`NurbsSurface::steps_at_cut`]).
    cut_shut: [bool; 2],
    /// The canal surface the net was proved on ([`NurbsSurface::with_proved_canal`], a net
    /// opened from a pin record's exact round), read only by its offset; every new surface
    /// is built without one, and a clone shares it.
    canal: Option<Arc<crate::canal::Canal>>,
    /// The surface this one is outside its domain the ruled run-on of
    /// ([`NurbsSurface::extended_over`] by [`crate::SideContinuity::Ruled`]), read only by
    /// [`NurbsSurface::steps`]; every other new surface is built without one, and a clone
    /// shares it.
    ruled_from: Option<Arc<RuledFrom<D>>>,
    /// The surface with a period this one is a piece of ([`NurbsSurface::as_piece_of`]), whose own
    /// formula encloses it; every other new surface is built without one, and a clone shares it.
    piece_of: Option<Arc<Self>>,
    /// What is known of each natural side beside its numbers, by [`Boundary::ALL`]'s order. Every new
    /// surface is built with [`SideOrigin::Unstated`] ones.
    sides: [SideOrigin<D>; 4],
}

/// What a net knows of one of its sides beside the side's numbers, which cannot tell a point written
/// as rounded products from a very short edge (row `PF7215`).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum SideOrigin<const D: usize> {
    /// Nothing: the side is what its numbers show.
    #[default]
    Unstated,
    /// The whole side is this point, and its homogeneous points are the point's products with the
    /// weights, rounded: known from the net this one was cut or edited from
    /// ([`NurbsSurface::with_poles_of`]), or stated by the writer of a record
    /// ([`NurbsSurface::with_stated_points`]).
    Point([f64; D]),
    /// The side is one point to rounding in a net read from a file that does not say whether it is one: a
    /// record saved before records stated such points (row `PF7215`), or a file of another system (row
    /// `PF8525`; [`NurbsSurface::with_older_sides`]). It may be a point or a very short edge. Only the offset
    /// reads it as a pole, as an estimate that owes `Owed::LegacyPole`; it is never taken as proof
    /// that the side has no width, never rewritten as a point, and never becomes [`Self::Point`].
    Older,
}

impl<const D: usize> SideOrigin<D> {
    /// The point the side is known to be.
    #[must_use]
    pub const fn point(self) -> Option<[f64; D]> {
        match self {
            Self::Point(p) => Some(p),
            Self::Unstated | Self::Older => None,
        }
    }

    /// This where it is [`Self::Older`]: what an edit that does not keep a side's point keeps.
    #[must_use]
    pub const fn older(self) -> Self {
        match self {
            Self::Older => Self::Older,
            Self::Unstated | Self::Point(_) => Self::Unstated,
        }
    }

    /// What is known of a side joined end to end from this one and `other`: the point both are, or
    /// [`Self::Older`] where either is.
    #[must_use]
    pub fn joined(self, other: Self) -> Self {
        match (self, other) {
            (Self::Older, _) | (_, Self::Older) => Self::Older,
            (Self::Point(a), Self::Point(b)) if a == b => self,
            _ => Self::Unstated,
        }
    }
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

/// The furthest copy of a net from its own that its lines are told on, in whole periods: to here a
/// number of turns and the ones beside it are whole numbers of `f64`, and a parameter's is found
/// to within the one step that corrects it ([`ParamDomain::turns`]).
const FURTHEST_COPY: f64 = (1_u64 << 50) as f64;

/// The most copies one range may meet for their lines to be listed.
const MOST_COPIES: i64 = 4096;

/// Where the line of the knot `own` (above the domain's start) lies on the copy `m` whole periods
/// `p` from the net's own, whose domain is `[a, b]`. The ends of the net's own copy are its
/// knots, bit for bit.
pub(crate) fn line_on([a, b]: [f64; 2], p: f64, own: f64, m: f64) -> f64 {
    if m == 0.0 {
        own
    } else if own < b {
        own + m * p
    } else if m == -1.0 {
        a
    } else {
        a + (m + 1.0) * p
    }
}

/// The knot span of one direction that holds a parameter, on the copy of the surface the
/// parameter is on ([`NurbsSurface::copy_span`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CopySpan {
    /// The span, by its index in the knots of the net it was asked for
    /// ([`NurbsSurface::formula`]'s for [`NurbsSurface::copy_span`]).
    pub span: usize,
    /// The whole periods the copy lies from the net's own: nought on it, and along a direction
    /// without a period.
    pub turns: f64,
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
    reason = "the patch tree, the hulls, the middles and the pole sides are caches, the canal a proof about the net, and the surface run on from and what is known of its sides how the net was made, not the surface"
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

impl<const D: usize> NurbsSurface<D> {
    /// The surface with control points `points` on the knots `u` (rows) and `v` (columns);
    /// rational with `weights`, a net of the same shape.
    ///
    /// For a net of its own: nothing is known of its sides beside their numbers. A net made from
    /// another surface's is made by [`Self::remade`], which asks what was known of that one's sides.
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
            cut_shut: [false; 2],
            patch_tree: OnceLock::new(),
            hulls: OnceLock::new(),
            middles: OnceLock::new(),
            pole_sides: Default::default(),
            canal: None,
            ruled_from: None,
            piece_of: None,
            sides: [SideOrigin::Unstated; 4],
        })
    }

    /// [`Self::new`] for a net made from another surface's, or from several: `sides` is what those know
    /// of the sides that are this net's, by [`Boundary::ALL`]'s order
    /// ([`Self::side_origins`]), [`SideOrigin::Unstated`] for a side that is none of theirs.
    /// A [`SideOrigin::Older`] side must be handed over even where the numbers are written anew: they may
    /// round onto one point, and would then read as a proof (row `PF7215`). A [`SideOrigin::Point`] the
    /// new numbers contradict is dropped ([`Self::with_stated_sides`]).
    ///
    /// # Errors
    ///
    /// Those of [`Self::new`].
    pub fn remade(
        u: KnotVector,
        v: KnotVector,
        points: Net<[f64; D]>,
        weights: Option<Net<f64>>,
        sides: [SideOrigin<D>; 4],
    ) -> Result<Self> {
        Ok(Self::new(u, v, points, weights)?.with_stated_sides(sides))
    }

    /// [`Self::remade`] from homogeneous points, as [`Self::from_homogeneous`].
    ///
    /// # Errors
    ///
    /// Those of [`Self::from_homogeneous`].
    pub fn remade_homogeneous(
        u: KnotVector,
        v: KnotVector,
        weighted: Net<[f64; D]>,
        weights: Net<f64>,
        sides: [SideOrigin<D>; 4],
    ) -> Result<Self> {
        Ok(Self::from_homogeneous(u, v, weighted, weights)?.with_stated_sides(sides))
    }

    /// The rational surface with homogeneous control points `(weighted[i][j],
    /// weights[i][j])`, that is `P[i][j] = weighted[i][j] / weights[i][j]`. As [`Self::new`], for a
    /// net of its own; one made from another surface's is made by [`Self::remade_homogeneous`].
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
            cut_shut: [false; 2],
            patch_tree: OnceLock::new(),
            hulls: OnceLock::new(),
            middles: OnceLock::new(),
            pole_sides: Default::default(),
            canal: None,
            ruled_from: None,
            piece_of: None,
            sides: [SideOrigin::Unstated; 4],
        })
    }

    /// The surface from parts an edit built from a valid surface, which satisfy every check
    /// of [`Self::new`] by construction: nothing is checked again. `rational` is the weights
    /// and the homogeneous points `w P`, each the shape of `points`.
    ///
    /// `sides` is what the source knew of the sides that are still this net's, asked of every edit so
    /// that none forgets it (row `PF7215`): [`SideOrigin::Older`] on every surviving side, whatever its
    /// numbers round to, and [`SideOrigin::Point`] only where every homogeneous point is still the
    /// point's rounded product with the weight, which is not checked here.
    pub(crate) fn from_valid_parts(
        u: KnotVector,
        v: KnotVector,
        points: Net<[f64; D]>,
        rational: Option<(Net<f64>, Net<[f64; D]>)>,
        sides: [SideOrigin<D>; 4],
    ) -> Self {
        Self {
            u,
            v,
            points,
            rational: rational.map(|(weights, weighted)| Rational { weights, weighted }),
            period: [None; 2],
            cut_shut: [false; 2],
            patch_tree: OnceLock::new(),
            hulls: OnceLock::new(),
            middles: OnceLock::new(),
            pole_sides: Default::default(),
            canal: None,
            ruled_from: None,
            piece_of: None,
            sides,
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
                // the products are scaled exactly
                self.sides,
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

    /// What is known of each side beside its numbers, by [`Boundary::ALL`]'s order (row `PF7215`).
    #[must_use]
    pub const fn side_origins(&self) -> &[SideOrigin<D>; 4] {
        &self.sides
    }

    /// The points the sides are known to be ([`SideOrigin::Point`]).
    pub(crate) fn pole_points(&self) -> [Option<[f64; D]>; 4] {
        self.sides.map(SideOrigin::point)
    }

    /// This surface with `sides` known of its sides: every homogeneous point of a side stated to be a
    /// point must be its rounded product with the weight.
    pub(crate) const fn with_side_origins(mut self, sides: [SideOrigin<D>; 4]) -> Self {
        self.sides = sides;
        self
    }

    /// Writes the control point at `(i, j)` as `a`, a rounding from what it was, its homogeneous point
    /// kept: only on a net just made, before anything is read from it.
    pub(crate) fn set_point(&mut self, i: usize, j: usize, a: [f64; D]) {
        if let Some(p) = self.points.row_mut(i).and_then(|row| row.get_mut(j)) {
            *p = a;
        }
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

    /// This surface as a piece of `whole`, cut from its copies along a direction with a period
    /// ([`NurbsSurface::copies_about`]) at lines [`NurbsSurface::knot_lines`] writes: each span of
    /// it is a span of `whole` moved by whole periods, on the same rows. The knots written round
    /// where the periods do, so the piece's own formula is a rounding off, and on a span hardly
    /// longer than the rounding more than one (row `PF7502`); [`NurbsSurface::copy_span`] then
    /// names the span and the turns of `whole`, whose formula takes the exact move, enclosed.
    #[must_use]
    pub fn as_piece_of(mut self, whole: Arc<Self>) -> Self {
        self.piece_of = Some(whole);
        self
    }

    /// The surface whose formula and knots a [`CopySpan`] of this one is read on: the one it is a
    /// piece of ([`NurbsSurface::as_piece_of`]), else itself.
    #[must_use]
    pub fn formula(&self) -> &Self {
        self.piece_of.as_deref().unwrap_or(self)
    }

    /// The surface with the periods `[u, v]` of the one it is an image of: the same parameters,
    /// or the same up to a sign or an exchange. A curve on it may run on past the domain's end
    /// as on that one, so the period goes with the parameters and is not proved again.
    pub(crate) fn with_periods_of(mut self, [u, v]: [Option<f64>; 2]) -> Self {
        self.period = [u, v];
        self.cut_shut = [
            u.is_some() && self.ends_alike(ParamAxis::U),
            v.is_some() && self.ends_alike(ParamAxis::V),
        ];
        self
    }

    /// Whether the net's first and last rows across `axis` are its ends and the same to the bit:
    /// points, weights and homogeneous points. Read where a period is recorded, on a net just made or
    /// just proved closed, whose rows were gone over for that.
    fn ends_alike(&self, axis: ParamAxis) -> bool {
        fn rows<P: PartialEq>(net: &Net<P>, axis: ParamAxis) -> bool {
            match axis {
                ParamAxis::U => net.row(0) == net.row(net.nrows().saturating_sub(1)),
                ParamAxis::V => net.rows().all(|r| r.first() == r.last()),
            }
        }
        self.knot_vector(axis).is_clamped()
            && rows(&self.points, axis)
            && self
                .rational
                .as_ref()
                .is_none_or(|r| rows(&r.weights, axis) && rows(&r.weighted, axis))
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

    /// Whether the surface may step at the cut of `axis`, where one copy of it meets the next: its
    /// two ends are not the same to the bit. A period is proved with such a step allowed
    /// ([`NurbsSurface::cut_gap`]). `false` for a direction without a period. Found when the period
    /// is recorded, so nothing is read here.
    #[must_use]
    pub const fn steps_at_cut(&self, axis: ParamAxis) -> bool {
        let ([pu, pv], [u, v]) = (&self.period, &self.cut_shut);
        match axis {
            ParamAxis::U => pu.is_some() && !*u,
            ParamAxis::V => pv.is_some() && !*v,
        }
    }

    /// Records the period of `axis` ([`NurbsSurface::with_period`], which proves it).
    pub(crate) fn set_period(&mut self, axis: ParamAxis, period: f64) {
        let k = match axis {
            ParamAxis::U => 0,
            ParamAxis::V => 1,
        };
        let shut = self.ends_alike(axis);
        if let (Some(slot), Some(kept)) = (self.period.get_mut(k), self.cut_shut.get_mut(k)) {
            (*slot, *kept) = (Some(period), shut);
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

    /// Whether whole periods along `axis` take a range onto all of the net's own knots: the
    /// domain's start and the period make its stored last knot, to the bit. Where the period
    /// rounded they end short of it or past it, and a range [`ParamDomain::wrapped`] moves home
    /// misses what lies between: the last spans, where they are short beside the domain's start.
    /// A range within the knots as it is needs no period. True along an axis with none.
    #[must_use]
    pub fn period_meets_knots(&self, axis: ParamAxis) -> bool {
        let d = self.knot_vector(axis).domain();
        self.period(axis).is_none_or(|p| d.min() + p == d.max())
    }

    /// Where the net's own copy ends along `axis`, a direction with a period: at the domain's start
    /// and the period, or at the stored last knot where that sum rounds to less
    /// ([`NurbsSurface::period_meets_knots`]), which can be whole spans before it. `None` along an
    /// axis with no period.
    #[must_use]
    pub fn period_end(&self, axis: ParamAxis) -> Option<f64> {
        let d = self.knot_vector(axis).domain();
        self.period(axis).map(|p| (d.min() + p).max(d.max()))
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

    /// The places [`NurbsSurface::home`] reads `t` at from below and from above: two only on the cut.
    pub(crate) fn homes(&self, axis: ParamAxis, t: f64) -> [f64; 2] {
        let (a, b) = self.knot_vector(axis).ends();
        let below = self.home(axis, t, Approach::Below).0;
        if a < below && below < b {
            return [below; 2];
        }
        [below, self.home(axis, t, Approach::Above).0]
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

    /// How far at most a parameter of `lo..hi` along `axis` moved home ([`NurbsSurface::home`]) is
    /// from the same one moved by whole periods exactly, a period further or nearer where it comes
    /// out past an end of the domain. `None` without a period.
    ///
    /// The point at a parameter is read where it was moved to, so along a span shorter than this it
    /// is any of the span's, or of the next one's: a bound on the surface over `lo..hi` on another
    /// copy holds the net's own over the range moved home and this much more, both ways. Always
    /// more than the parameter is off by, so the range so widened has some width wherever one of
    /// its parameters comes out in the domain.
    ///
    /// `home` rounds `t - a`, the period added to a remainder below nought, and `a` added again,
    /// each by half an ulp at most; the period itself is the domain's length rounded so. The
    /// halves are counted whole, which covers this sum's own rounding. A move rounded once from its
    /// exact place ([`ParamDomain::turned_to`]) is off by less.
    #[must_use]
    pub fn home_off(&self, axis: ParamAxis, lo: f64, hi: f64) -> Option<f64> {
        let p = self.period(axis)?;
        let (a, b) = self.knot_vector(axis).ends();
        let far = (lo - a).abs().max((hi - a).abs());
        let off = f64::EPSILON * (far + p + a.abs().max(b.abs()));
        off.is_finite().then_some(off)
    }

    /// The distinct knots of `axis` strictly inside `(lo, hi)`, lowest first, as a range on
    /// any copy of the surface reads them (PF826). Without a period, the knot vector's own
    /// breakpoints. Along a direction with a period, each copy's too, a whole number of
    /// periods from the net's own: the inner knots of every copy the range meets, and each
    /// place one copy meets the next (the domain's end, which a closed net need not cross
    /// smoothly). The two ends of the net's own copy are given as its knots, bit for bit.
    ///
    /// The range is a face's or a box's, a few periods at most: the iterator goes through every
    /// copy from `lo`'s to `hi`'s. On each the first line is found by a binary search and the walk
    /// ends at the first past `hi`, so a short range of a net of many knots (a thread's flank,
    /// hundreds of them) reads its own lines and not the net's. `None` where the lines cannot be told ([`NurbsSurface::copies_met`],
    /// or an end is `NaN`): a caller that proves something of a range without lines has no proof
    /// there.
    pub fn knot_lines(
        &self,
        axis: ParamAxis,
        lo: f64,
        hi: f64,
    ) -> Option<impl Iterator<Item = KnotLine> + '_> {
        if lo.is_nan() || hi.is_nan() {
            return None;
        }
        let kv = self.knot_vector(axis);
        let ends @ (a, b) = kv.ends();
        let knots = kv.knots();
        let period = self.period(axis);
        let below = knots.partition_point(|&k| k < b);
        let through = knots.partition_point(|&k| k <= b);
        // without a period the domain's ends are lines too; with one, a copy's start is the
        // one below's end, given there, and its end is told apart: moved, it is rounded another way
        let (from, to, copies) = match period {
            None => (knots.partition_point(|&k| k < a), through, 0..=0),
            Some(_) => (
                knots.partition_point(|&k| k <= a),
                below,
                self.copies_met(axis, lo, hi)?,
            ),
        };
        let inner = knots.get(from..to).unwrap_or_default();
        Some(copies.flat_map(move |m| {
            let at = move |own: f64| period.map_or(own, |p| line_on(ends.into(), p, own, m as f64));
            let mut rest = inner
                .get(inner.partition_point(|&k| at(k) <= lo)..)
                .unwrap_or_default();
            let lines = core::iter::from_fn(move || {
                let &own = rest.first()?;
                let line = at(own);
                if line >= hi {
                    return None;
                }
                let times = rest.iter().take_while(|&&k| k <= own).count();
                rest = rest.get(times..).unwrap_or_default();
                Some(KnotLine {
                    at: line,
                    own,
                    times,
                })
            });
            let join = period.map(|_| KnotLine {
                at: at(b),
                own: b,
                times: through - below,
            });
            lines.chain(join.filter(|l| lo < l.at && l.at < hi))
        }))
    }

    /// [`NurbsSurface::knot_lines`] with each distinct knot the walk reads, `None` for one that is
    /// not a line of the range: a caller that bounds its work counts them, as the lines alone do not
    /// say how many knots were passed over between two.
    pub fn knot_line_steps(
        &self,
        axis: ParamAxis,
        lo: f64,
        hi: f64,
    ) -> Option<impl Iterator<Item = Option<KnotLine>> + '_> {
        if lo.is_nan() || hi.is_nan() {
            return None;
        }
        let kv = self.knot_vector(axis);
        let (a, b) = kv.ends();
        let period = self.period(axis);
        let copies = match period {
            None => 0..=0,
            Some(_) => self.copies_met(axis, lo, hi)?,
        };
        Some(copies.flat_map(move |m| {
            let m = m as f64;
            kv.breakpoints().map(move |(own, times)| {
                let at = match period {
                    None => own,
                    // A copy's start is the one below's end, listed there.
                    Some(_) if own == a => return None,
                    Some(p) => line_on([a, b], p, own, m),
                };
                (lo < at && at < hi).then_some(KnotLine { at, own, times })
            })
        }))
    }

    /// Whether [`NurbsSurface::knot_lines`] of the range has a line, by a binary search of the knots on
    /// each copy instead of a walk past those outside the range. Every copy between the first and the last
    /// has a line of its own, so few copies are searched. `None` where the lines cannot be told.
    #[must_use]
    pub fn knot_line_between(&self, axis: ParamAxis, lo: f64, hi: f64) -> Option<bool> {
        if lo.is_nan() || hi.is_nan() {
            return None;
        }
        let ends @ (a, b) = self.knot_vector(axis).ends();
        let knots = self.knots(axis);
        // a net without a period has its domain's ends for lines too
        let period = self.period(axis);
        let (from, to, mut copies) = match period {
            None => (
                knots.partition_point(|&k| k < a),
                knots.partition_point(|&k| k <= b),
                0..=0,
            ),
            Some(_) => (
                knots.partition_point(|&k| k <= a),
                knots.partition_point(|&k| k < b),
                self.copies_met(axis, lo, hi)?,
            ),
        };
        let inner = knots.get(from..to).unwrap_or_default();
        Some(copies.any(|m| {
            let at = |own: f64| period.map_or(own, |p| line_on(ends.into(), p, own, m as f64));
            let next = inner.get(inner.partition_point(|&k| at(k) <= lo));
            // where one copy meets the next, told apart: moved, it is rounded another way
            let join = period.map(|_| at(b));
            (next.map(|&k| at(k)).into_iter().chain(join)).any(|x| lo < x && x < hi)
        }))
    }

    /// The copies of the surface from the one `lo` is on to the one `hi` is on along `axis`, each as
    /// its whole periods from the net's own (row `PF7502`). `None` without a period, and where they
    /// cannot be told one by one: an end not finite, one so many periods out
    /// that whole numbers of turns run together in `f64`, or more than a few thousand
    /// copies between them.
    #[must_use]
    pub fn copies_met(
        &self,
        axis: ParamAxis,
        lo: f64,
        hi: f64,
    ) -> Option<core::ops::RangeInclusive<i64>> {
        // Each end's copy as `ParamDomain::turns` finds it: the quotient's own floor is a copy
        // off where it rounds across a whole number, and the cut just above `lo` was missed.
        let (first, last) = (self.turns_to(axis, lo)?, self.turns_to(axis, hi)?);
        let (first, last) = (first as i64, last as i64);
        (last - first < MOST_COPIES).then_some(first..=last)
    }

    /// The whole periods `t` lies from the net's own copy, where that is a number it can be told
    /// from its neighbours by ([`FURTHEST_COPY`]).
    fn turns_to(&self, axis: ParamAxis, t: f64) -> Option<f64> {
        let turns = self.param_domain(axis).turns(t)?;
        (turns.abs() <= FURTHEST_COPY).then_some(turns)
    }

    /// The knot span that holds `t` along `axis`, from `side` at a knot line, on the copy of the
    /// surface `t` is on: the piece the surface is at `t`, wherever `t` lies along a direction it
    /// repeats in. The lines are where [`NurbsSurface::knot_lines`] writes them, so a parameter
    /// on one is on it here too. Without a period [`KnotVector::span`], the end spans past the
    /// domain's ends; `None` where `t` is not finite, or too many periods out for its copy to be told
    /// ([`NurbsSurface::copies_met`]).
    ///
    /// The span is one of [`NurbsSurface::formula`], whose formula takes the parameter moved back by
    /// the turns ([`NurbsSurface::turned_home`]). Past the last line of a piece
    /// ([`NurbsSurface::as_piece_of`]) it is the piece's end span carried on.
    #[must_use]
    pub fn copy_span(&self, axis: ParamAxis, t: f64, side: Approach) -> Option<CopySpan> {
        let on = self.row_span(axis, t, side)?;
        let Some(whole) = &self.piece_of else {
            return Some(on);
        };
        // a span's lower knot is a line of the whole surface, written alike on both
        let from = *self.knot_vector(axis).knots().get(on.span)?;
        let of = whole.row_span(axis, from, Approach::Above)?;
        Some(CopySpan {
            span: of.span,
            turns: of.turns + on.turns,
        })
    }

    /// [`NurbsSurface::copy_span`] by this net's own knots and rows, a piece's too.
    #[must_use]
    pub fn row_span(&self, axis: ParamAxis, t: f64, side: Approach) -> Option<CopySpan> {
        let kv = self.knot_vector(axis);
        let own = |span: usize| CopySpan { span, turns: 0.0 };
        let (a, b) = kv.ends();
        let inside = match side {
            Approach::Above => a <= t && t < b,
            Approach::Below => a < t && t <= b,
        };
        let Some(p) = self.period(axis).filter(|_| !inside) else {
            return kv.span(t, side).ok().map(own);
        };
        // The quotient may be one copy off at a line that rounds: the lines as written decide.
        let mut m = self.turns_to(axis, t)?;
        let (start, end) = (line_on([a, b], p, b, m - 1.0), line_on([a, b], p, b, m));
        if t < start || (t == start && side == Approach::Below) {
            m -= 1.0;
        } else if t > end || (t == end && side == Approach::Above) {
            m += 1.0;
        }
        if m == 0.0 {
            return kv.span(t, side).ok().map(own);
        }
        let first = kv.degree();
        let knots = kv.knots();
        let within = knots.get(first..knots.len().checked_sub(first)?)?;
        let at = |k: f64| {
            if k <= a {
                line_on([a, b], p, b, m - 1.0)
            } else {
                line_on([a, b], p, k.min(b), m)
            }
        };
        let below = within.partition_point(|&k| match side {
            Approach::Above => at(k) <= t,
            Approach::Below => at(k) < t,
        });
        Some(CopySpan {
            span: first + below.checked_sub(1)?,
            turns: m,
        })
    }

    /// `x` along `axis`, on the copy `turns` whole periods from the net's own, on the net's own
    /// ([`ParamDomain::turned_back`]): what the formula of a [`CopySpan`] takes.
    #[must_use]
    pub fn turned_home(&self, axis: ParamAxis, turns: f64, x: Ivl) -> Ivl {
        if turns == 0.0 {
            return x;
        }
        self.formula().param_domain(axis).turned_back(x, turns)
    }

    /// How far at most the line [`NurbsSurface::knot_lines`] writes at `line` is from its knot
    /// moved by whole periods exactly, by which points are read ([`NurbsSurface::home`]): between
    /// the two a point is on the line's other side. Nought where the line does not round, and
    /// `None` where `line` is no line's place.
    #[must_use]
    pub fn line_off(&self, axis: ParamAxis, line: f64) -> Option<f64> {
        let knots = self.formula().knot_vector(axis).knots();
        // from the span on each side: at a cut the two are on two copies
        let side = |side: Approach| {
            let on = self.copy_span(axis, line, side)?;
            let knot = *knots.get(match side {
                Approach::Above => on.span,
                Approach::Below => on.span + 1,
            })?;
            let own = self.turned_home(axis, on.turns, Ivl::from(line));
            if own.lo == knot && own.hi == knot {
                return Some(0.0);
            }
            let off = (own - Ivl::from(knot)).mag();
            (off <= 8.0 * f64::EPSILON * line.abs().max(knot.abs())).then_some(off)
        };
        Some(side(Approach::Below)?.max(side(Approach::Above)?))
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
                (q.iter().zip(p)).all(|(&q, &p)| scx_num::eft::exact_product(first, p, q))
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
                // (equal rows of points and weights are equal rows of points)
                cut_shut: self.cut_shut,
                canal: None,
                ruled_from: None,
                piece_of: None,
                sides: self.sides.map(SideOrigin::older),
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
    ///
    /// A side none of whose points changes keeps all that is known of it, and one with a point moved
    /// keeps [`SideOrigin::Older`]: moved alike, its points can round onto one.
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
        let mut sides = self.sides;
        for (origin, side) in sides.iter_mut().zip(Boundary::ALL) {
            if !self.same_side(&points, side) {
                *origin = origin.older();
            }
        }
        Ok(Self::from_valid_parts(
            self.u.clone(),
            self.v.clone(),
            points,
            rational,
            sides,
        ))
    }

    /// Whether the surface has weights.
    #[must_use]
    pub const fn is_rational(&self) -> bool {
        self.rational.is_some()
    }
}

/// Each direction's knots are continuous inside the domain.
pub(crate) fn check_knots(u: &KnotVector, v: &KnotVector) -> Result<()> {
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
    use scx_base::hash::Rng;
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
                .unwrap()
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
            .unwrap()
            .map(|k| k.times)
            .collect();
        assert_eq!(times, vec![1, 3, 1]);
        for s in [&open, &closed] {
            assert!(s.knot_lines(ParamAxis::U, f64::NAN, 1.0).is_none());
            assert!(s.knot_line_between(ParamAxis::U, f64::NAN, 1.0).is_none());
        }
    }

    /// Whether there is a line is told as the list of them tells it: open and closed, clamped and not, from
    /// and to a line and a step beside it, on copies near and far, with a period that rounds. The
    /// list itself is the walk over every knot's, bit for bit.
    #[test]
    fn a_knot_line_between_is_told_as_the_list_tells_it() {
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let of = |u: Vec<f64>| {
            let u = KnotVector::new(2, u).unwrap();
            let n = u.point_count();
            let points = (0..n)
                .flat_map(|i| {
                    let x = i as f64;
                    [0.0, 1.0].map(|z| [x, x * x, z])
                })
                .collect();
            NurbsSurface::new(u, v.clone(), Net::new(n, 2, points).unwrap(), None).unwrap()
        };
        let mut nets = vec![
            of(vec![0.1, 0.1, 0.1, 0.3, 0.3, 0.7, 0.8, 0.8, 0.8]),
            of((0..10).map(|i| 0.1 * f64::from(i)).collect()),
        ];
        let ring = [[2.0, 0.0], [2.0, 3.0], [-2.0, 3.0], [-2.0, 0.0], [2.0, 0.0]];
        let points = (ring.iter())
            .flat_map(|&[x, y]| [0.0, 1.0].map(|z| [x, y, z]))
            .collect();
        let u = KnotVector::new(2, vec![0.1, 0.1, 0.1, 0.3, 0.7, 0.8, 0.8, 0.8]).unwrap();
        let ring = NurbsSurface::new(u, v.clone(), Net::new(5, 2, points).unwrap(), None).unwrap();
        nets.push(ring.with_period(ParamAxis::U).unwrap());
        for net in nets {
            let period = net.period(ParamAxis::U).unwrap_or(0.7);
            let own: Vec<f64> = net.knots(ParamAxis::U).to_vec();
            for far in [0.0, 1000.0] {
                let at: Vec<f64> = [-2.0, -1.0, 0.0, 1.0, 2.0]
                    .iter()
                    .flat_map(|m| own.iter().map(move |k| k + (m + far) * period))
                    .flat_map(|x| [x.next_down(), x, x.next_up(), x + 0.05])
                    .collect();
                for &lo in &at {
                    for &hi in &at {
                        let told = |l: KnotLine| (l.at.to_bits(), l.own.to_bits(), l.times);
                        let listed: Option<Vec<_>> =
                            (net.knot_lines(ParamAxis::U, lo, hi)).map(|l| l.map(told).collect());
                        let walked: Option<Vec<_>> = (net.knot_line_steps(ParamAxis::U, lo, hi))
                            .map(|l| l.flatten().map(told).collect());
                        assert_eq!(listed, walked, "{lo:e} {hi:e}");
                        let listed = listed.map(|l| !l.is_empty());
                        assert_eq!(
                            net.knot_line_between(ParamAxis::U, lo, hi),
                            listed,
                            "{lo:e} {hi:e}"
                        );
                    }
                }
            }
        }
    }

    /// Row `PF7502`: so many periods out that `m + 1` is `m` in `f64`, no copy can be told from the
    /// next. The lines are refused there, not listed for ever and not said to be none; nearer they
    /// are the copies' own, on both sides.
    #[test]
    fn lines_too_far_out_to_tell_are_refused() {
        let flat = |knots| KnotVector::new(1, knots).unwrap();
        let points = [0.0, 1.0, 0.0]
            .iter()
            .flat_map(|&x| [0.0, 1.0].map(|z| [x, 0.0, z]))
            .collect();
        let net = Net::new(3, 2, points).unwrap();
        let s = NurbsSurface::new(
            flat(vec![0.0, 0.0, 0.5, 1.0, 1.0]),
            flat(vec![0.0, 0.0, 1.0, 1.0]),
            net,
            None,
        )
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap();
        let lines = |lo: f64, hi: f64| -> Option<Vec<f64>> {
            Some(s.knot_lines(ParamAxis::U, lo, hi)?.map(|l| l.at).collect())
        };
        let far = (1_u64 << 53) as f64;
        for [lo, hi] in [
            [far, far + 2.0],
            [-far - 2.0, -far],
            [far + 2.0; 2],
            [-far - 2.0; 2],
            [1e300, 1e300],
            [0.0, 1e6],
            [-1e6, 0.0],
            [0.0, f64::INFINITY],
        ] {
            assert_eq!(lines(lo, hi), None, "{lo} {hi}");
            assert_eq!(s.copies_met(ParamAxis::U, lo, hi), None, "{lo} {hi}");
        }
        for t in [far + 2.0, -far - 2.0, 1e300, -1e300] {
            for side in [Approach::Below, Approach::Above] {
                assert_eq!(s.copy_span(ParamAxis::U, t, side), None, "{t}");
            }
        }
        // 4096 copies are listed, one more is not
        let met = |hi: f64| s.copies_met(ParamAxis::U, 0.25, hi);
        assert_eq!((met(4095.25), met(4096.25)), (Some(0..=4095), None));
        let near = (1_u64 << 49) as f64;
        for m in [near, -near] {
            assert_eq!(lines(m + 0.25, m + 1.25), Some(vec![m + 0.5, m + 1.0]));
            let on = s.copy_span(ParamAxis::U, m + 0.75, Approach::Above);
            assert_eq!(on.map(|c| (c.span, c.turns)), Some((2, m)));
        }
    }

    /// Row `PF7502`: a parameter's span is found on the copy it is on, with the lines where
    /// [`NurbsSurface::knot_lines`] writes them (periods whose copies round among them), and its
    /// place on the net's own copy is the one points are read at.
    #[test]
    fn a_span_is_found_on_the_copy_the_parameter_is_on() {
        for (a, by) in [(0.0, 1.0), (0.1, 0.1), (-7.3, 0.7), (1e3, 1.0 / 3.0)] {
            let u = [0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0].map(|k| a + k * by);
            let ring = [[2.0, 0.0], [2.0, 3.0], [-2.0, 3.0], [-2.0, 0.0], [2.0, 0.0]];
            let points = ring
                .iter()
                .flat_map(|&[x, y]| [0.0, 1.0].map(|z| [x, y, z]));
            let s = NurbsSurface::new(
                kv(2, &u),
                kv(1, &[0.0, 0.0, 1.0, 1.0]),
                Net::new(5, 2, points.collect()).unwrap(),
                None,
            )
            .unwrap()
            .with_period(ParamAxis::U)
            .unwrap();
            let span = |t: f64, side| {
                let on = s.copy_span(ParamAxis::U, t, side).unwrap();
                (on.turns, on.span)
            };
            let lines: Vec<f64> = s
                .knot_lines(ParamAxis::U, a - 7.5 * by, a + 13.5 * by)
                .unwrap()
                .map(|l| l.at)
                .collect();
            assert_eq!(lines.len(), 21);
            for (i, &t) in lines.iter().enumerate() {
                // the first line is the second inner knot of the copy three below
                let place = |i: usize| (((i + 1) / 3) as f64 - 3.0, 2 + (i + 1) % 3);
                assert_eq!(span(t, Approach::Below), place(i), "{t}");
                assert_eq!(span(t.next_down(), Approach::Above), place(i), "{t}");
                assert_eq!(span(t, Approach::Above), place(i + 1), "{t}");
                assert_eq!(span(t.next_up(), Approach::Below), place(i + 1), "{t}");
                let (turns, _) = span(t, Approach::Above);
                let own = s.turned_home(ParamAxis::U, turns, Ivl::from(t));
                let (home, _) = s.home(ParamAxis::U, t, Approach::Above);
                // a line that rounds down is a hair before the place it is of, on the copy below
                let off = own.mid() - home;
                let p = s.period(ParamAxis::U).unwrap();
                let off = off - (off / p).round() * p;
                assert!(off.abs() < 1e-14 * (1.0 + t.abs()), "{t}: {off:e}");
            }
            let long = s.copies_about(ParamAxis::U, -3..=3, 0).unwrap();
            let kept: Vec<f64> = long
                .knot_lines(ParamAxis::U, a - 7.5 * by, a + 11.5 * by)
                .unwrap()
                .map(|l| l.at)
                .collect();
            assert_eq!(kept, lines[..kept.len()]);
        }
    }

    /// Row `PF7502`: a line moved by a period rounds, and by a span hardly longer than that the
    /// copied net is off the surface. Proofs on a piece read the surface's own formula, and points
    /// are read on the side of the written line they are asked from.
    #[test]
    fn a_piece_s_formula_is_the_surface_s_where_its_knots_round() {
        let narrow = 0.1 + 1.0 / f64::from(1_u32 << 18) / f64::from(1_u32 << 18);
        let ring = [[0.0, 5.0], [0.0, 0.0], [10.0, 0.0], [0.0, 5.0]];
        let points = ring
            .iter()
            .flat_map(|&[x, y]| [0.0, 1.0].map(|z| [x, y, z]));
        let s = NurbsSurface::new(
            kv(1, &[0.0, 0.0, 0.1, narrow, 1.0, 1.0]),
            kv(1, &[0.0, 0.0, 1.0, 1.0]),
            Net::new(4, 2, points.collect()).unwrap(),
            None,
        )
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap();
        let copies = s.copies_about(ParamAxis::U, 0..=2, 1).unwrap();
        let piece = copies.clone().as_piece_of(Arc::new(s.clone()));
        let (line, next) = (0.1 + 1.0, narrow + 1.0);
        assert!(s.line_off(ParamAxis::U, line).unwrap() > 0.0);
        assert_eq!(s.line_off(ParamAxis::U, 0.1), Some(0.0));
        assert_eq!(s.line_off(ParamAxis::U, 1.05), None);
        let over = |t: f64, side| {
            let on = piece.copy_span(ParamAxis::U, t, side).unwrap();
            assert_eq!(Some(on), s.copy_span(ParamAxis::U, t, side), "{t}");
            let u = piece.turned_home(ParamAxis::U, on.turns, Ivl::from(t));
            let of = piece.formula();
            let at = [u, Ivl::from(0.5)];
            let jet = of.partials_over_piece::<0>([on.span, 1], at, crate::About::Middle);
            jet.unwrap().get(0, 0).unwrap()
        };
        let mut most = 0.0_f64;
        for t in [1.05, line, 0.5 * (line + next), next, 1.7] {
            // on a line that rounds a point may be on either side of it: both pieces are asked
            let (below, above) = (over(t, Approach::Below), over(t, Approach::Above));
            for side in [Approach::Below, Approach::Above] {
                let p = s.point([t, 0.5], [side, Approach::Above]).unwrap();
                let q = copies.point([t, 0.5], [side, Approach::Above]).unwrap();
                for (((b, a), p), q) in below.iter().zip(above).zip(p).zip(q) {
                    let x = b.hull(a);
                    assert!(x.lo - 1e-12 <= p && p <= x.hi + 1e-12, "{t}: {p} {x:?}");
                    most = most.max((p - q).abs());
                }
            }
        }
        // read as it is, the copied net is this far off
        assert!(most > 1e-5 && most < 1e-3, "{most:e}");
    }

    /// A ring closed along u whose knots go from `-2^40`, and its period with them: where their sum
    /// rounds to less than the last knot the ring's own copy still ends on that knot, and where it
    /// rounds to more, at the sum. Along v there is no period.
    #[test]
    fn a_period_ends_no_sooner_than_the_last_knot() {
        let (b, unit) = (-1_099_511_627_776.0_f64, 1.0 / 16384.0);
        for (first, last, sum) in [
            (0.0, 1.0, 1.0),
            (b, unit, 0.0),
            (b, 3.0 * unit, 4.0 * unit),
            (b, 4.0 * unit, 4.0 * unit),
        ] {
            let mid = 0.5 * first + 0.5 * last;
            let points = [0.0, 1.0, 0.0]
                .iter()
                .flat_map(|&x| [[x, 0.0, 0.0], [x, 1.0, 0.0]])
                .collect();
            let (round, line) = (
                kv(1, &[first, first, mid, last, last]),
                kv(1, &[0.0, 0.0, 1.0, 1.0]),
            );
            let n = NurbsSurface::new(round, line, Net::new(3, 2, points).unwrap(), None).unwrap();
            assert_eq!(n.period_end(ParamAxis::U), None);
            let n = n.with_period(ParamAxis::U).unwrap();
            assert_eq!(first + n.period(ParamAxis::U).unwrap(), sum);
            assert_eq!(n.period_end(ParamAxis::U), Some(last.max(sum)), "{last}");
            assert_eq!(n.period_end(ParamAxis::V), None);
        }
    }
}
