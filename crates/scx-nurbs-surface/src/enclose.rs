// Written for solidcorex. Apache-2.0.
//! Enclosures: every partial `S^(a,b)`, `a + b <= N`, of a surface over a box of its
//! parameters, as intervals that hold the partial at every point of the box (research 63
//! §2.6, NS4).
//!
//! - [`NurbsSurface::partials_over_piece`]: one polynomial piece (a span of each direction)
//!   over a box, the piece continued past its span where the box reaches out of it;
//! - [`NurbsSurface::partials_over`]: a box anywhere in the domain, cut at the knot lines
//!   strictly inside it, each part enclosed on its own piece, and the enclosures' hull;
//! - [`NurbsSurface::partials_over_copies`]: the partials' values over a box that may run
//!   across a periodic direction's cut or be a period wide, each copy's part as above.
//!
//! The form is the pin's (`geom::nurbs_enclosure`): a centred Taylor form. The homogeneous
//! surface's partials `H^(i,j)`, every `i <= p`, `j <= q`, are taken in intervals at the
//! box's middle `m` (A2.3's basis derivatives at the point `m`, so only rounding widens
//! them); the piece is a polynomial of degree `(p, q)`, so its Taylor series about `m` is
//! finite and
//!
//! `A^(a,b)(x) = Σ_{i >= a, j >= b} H^(i,j)(m) (x_u - m_u)^(i-a) / (i-a)! · (x_v - m_v)^(j-b) / (j-b)!`
//!
//! is exact for every `x`: the box `[du] × [dv] = box - m` in place of `x - m` encloses it.
//! A rational surface then divides by the weight function in intervals (A4.4, the quotient
//! [`NurbsSurface::jet`] takes in doubles). [`About`] picks the point the quotient is taken
//! about: far from the origin, `S - o` for an `o` near the box keeps the quotient's
//! `w^(i,j) S^(k-i,l-j)` terms small.
//!
//! Both sums are tensor products, and they are summed one direction at a time (research 73
//! §30, SM12b): about a quarter of the pin's products for a bicubic surface, and a direction
//! one point wide drops its Taylor terms past order 0, which are exactly zero. The quotient
//! is the pin's, in its order, less its terms in a weight partial past a degree (or past
//! the orders a point-wide direction holds), which are exactly zero (SD3). So the enclosures are not the pin's bits: each holds the true
//! partials (the proof is at `piece_in`) and lies inside the pin's but for rounding, which the
//! differential test checks. A polynomial surface skips the weight function and the
//! quotient, whose weights there are intervals holding 1 and 0 (the pin's numerator, inside
//! its enclosure by inclusion isotonicity).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `nurbs_partials_over_piece`, `nurbs_partials_over_piece_about` | [`NurbsSurface::partials_over_piece`] with [`About::Origin`], [`About::Point`] |
//! | `partials_over_piece(.., Shift::Middle)` (crate-only) | [`About::Middle`] |
//! | `partials_over_piece(.., weights: Some(w), ..)` (crate-only: the weight cut to a certificate's) | not ported: a cut no caller can check is unsound in a public method |
//! | `nurbs_partials_over_box`, `nurbs_partials_over_box_about` | [`NurbsSurface::partials_over`] |
//! | `Partials<Ivl>` (orders to `MAX_K` = 13) | [`SurfaceJet`]`<[Ivl; D], N>` (orders to [`MAX_ORDER`] = 31) |
//! | `Unsupported`: an order past `MAX_K` | [`NurbsSurfaceError::Basis`] over `NurbsError::DerivativeOrder`, as [`NurbsSurface::jet`] |
//! | `Unsupported`: a box past the knots, a crossed knot below the continuity | [`EnclosureCause::BoxOutside`], [`EnclosureCause::BelowContinuity`]: the caller's data, `Refused` |
//! | none: a span index is trusted, a box is not checked | [`EnclosureCause::NotAPiece`], [`EnclosureCause::BoxNotFinite`] |
//! | `SectionNotProved(FaceWeightPositive)` | [`EnclosureCause::WeightsNotPositive`], `Unsupported` (a smaller box may prove them) |
//! | `ders_basis`'s `p!/(p-k)!` as a double | the same double while it is exact (below 2^53, every degree the pin allows), an outward interval past it |
//! | `MiddleMemo`, `partials_over_piece_memo`, `over_box_memo` (a net's memo, a thread's `SHARED_MEMOS` across solves) | `Middles`, held by the surface and used by every enclosure: the same bits (SD361); it keeps each box's enclosure too, beyond the pin (SD361 slice 2) |
//!
//! The scratch the tables need is sized by the degrees (research 66 §4.1, `OpenNURBS`'s one
//! buffer): on the stack up to degree 7 each way in three dimensions, on the heap past it.

use std::collections::HashMap;
use std::sync::Mutex;

use scx_num::hash::FixedState;
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_nurbs::{Approach, KnotVector, MAX_ORDER, NurbsError};

use crate::{EnclosureCause, NurbsSurface, NurbsSurfaceError, ParamAxis, Result};

/// The point the partials are enclosed about: the partials of `S - o`, whose order-0 entry
/// is a box around `S - o` and whose others are `S`'s.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum About<const D: usize> {
    /// The origin: the partials of `S`.
    Origin,
    /// `o`: the partials of `S - o` (the pin's `_about` forms). Narrower than those of `S`
    /// where the weights vary and the box lies far from the origin; `o` near the box is best.
    Point([f64; D]),
    /// The surface's point at the middle of each piece's box, added back to the order-0
    /// entry: the partials of `S`, as narrow as [`About::Point`] at that point. Where that
    /// point is not finite, [`About::Origin`].
    Middle,
}

/// The point interval 0.
const IZ: Ivl = Ivl::new(0.0, 0.0);

/// The scratch on the stack: the tables of degree 7 each way in three dimensions (an
/// order of [`scx_nurbs`]'s small basis width, 8), 8 KiB.
const STACK: usize = 512;

/// The smaller stack tier: a bicubic surface in three dimensions needs 136.
const SMALL: usize = 144;

/// The smallest stack tier: an expansion's Taylor sums need 40 for a bicubic surface in
/// three dimensions.
const TINY: usize = 48;

/// The middle stack tier: a biquadratic surface in three dimensions (the conics' and the
/// quadrics' NURBS form) needs 81 for its whole enclosure.
const MID: usize = 96;

impl<const D: usize> NurbsSurface<D> {
    /// The partials `S^(a,b)`, `a + b <= N`, of the polynomial piece on the spans `span =
    /// [u span, v span]` over the box `uv = [u range, v range]`, enclosed: each interval
    /// holds that partial of the piece at every point of the box. The piece is the
    /// polynomial the surface is on its spans, continued past them where the box reaches out
    /// (the knot vector's span indices, `p <= i < count` with `U[i] < U[i + 1]`, as
    /// [`KnotVector::span`] returns them).
    ///
    /// An end of an interval may be infinite where the arithmetic overflows (an enclosure
    /// still, of nothing useful).
    ///
    /// Errors with [`NurbsSurfaceError::Basis`] over `NurbsError::DerivativeOrder` when `N`
    /// is above [`MAX_ORDER`]; then, u before v, with [`EnclosureCause::NotAPiece`] for a
    /// span that is not one and [`EnclosureCause::BoxNotFinite`] for a range whose ends are
    /// not finite and in order; and with [`EnclosureCause::WeightsNotPositive`] where the
    /// weight function's enclosure is not positive (the box is too wide for this form:
    /// smaller ones may succeed).
    pub fn partials_over_piece<const N: usize>(
        &self,
        span: [usize; 2],
        uv: [Ivl; 2],
        about: About<D>,
    ) -> Result<SurfaceJet<[Ivl; D], N>> {
        check_order::<N>()?;
        for (axis, k) in AXES.into_iter().zip(span) {
            check_piece(axis, self.knot_vector(axis), k)?;
        }
        for (axis, t) in AXES.into_iter().zip(uv) {
            check_range(axis, t)?;
        }
        self.piece::<N>(span, uv, about)
    }

    /// The partials `S^(a,b)`, `a + b <= N`, over the box `uv = [u range, v range]` of the
    /// domain, enclosed: the box cut at the knot lines strictly inside it, each part
    /// enclosed on its own piece ([`NurbsSurface::partials_over_piece`]), and the hull.
    ///
    /// Every point of the box lies in some closed part, where that piece is the surface, so
    /// each interval holds that partial of the surface at every point, from either side on
    /// a knot line inside the box. A box that ends on a knot line holds there its own side's
    /// partials; a box of zero width on a knot line strictly inside the domain holds both
    /// sides'. A use that integrates over the box (a mean-value form) needs the surface
    /// continuous across the lines it crosses: a crossed line where the degree minus the
    /// knot's multiplicity is below `continuity` is refused (`continuity = 0` refuses
    /// none: the surface is continuous everywhere).
    ///
    /// Along a direction with a period, a range on one other copy is read on the domain, a
    /// whole number of periods over (PF826).
    ///
    /// Errors as [`NurbsSurface::partials_over_piece`] for the order, the ranges and the
    /// weights; with [`EnclosureCause::BoxOutside`] for a range not inside the domain and
    /// [`EnclosureCause::BelowContinuity`] for a crossed knot line, each direction's checked
    /// before any part is enclosed, u before v.
    pub fn partials_over<const N: usize>(
        &self,
        uv: [Ivl; 2],
        continuity: usize,
        about: About<D>,
    ) -> Result<SurfaceJet<[Ivl; D], N>> {
        check_order::<N>()?;
        let [u, v] = uv;
        let (u, v) = (
            self.on_own_copy(ParamAxis::U, u),
            self.on_own_copy(ParamAxis::V, v),
        );
        let us = cuts(ParamAxis::U, self.knot_vector(ParamAxis::U), u, continuity)?;
        let vs = cuts(ParamAxis::V, self.knot_vector(ParamAxis::V), v, continuity)?;
        self.hull_of_parts(us, &vs, about)
    }

    /// `t` moved by whole periods onto the domain where the surface repeats along `axis` and
    /// `t` lies on one other copy (PF826): the partials there are the same, as the surface is.
    /// The range is rounded outward and taken to the cut where it passes it by a rounding only
    /// ([`ParamDomain::wrapped`](scx_num::domain::ParamDomain::wrapped)). A range on the domain, across a cut (the net need not cross
    /// it smoothly, and a mean-value form over it would need it to), or of a direction with no
    /// period, is as given.
    fn on_own_copy(&self, axis: ParamAxis, t: Ivl) -> Ivl {
        if self.period(axis).is_none() || !t.is_finite() {
            return t;
        }
        match self.param_domain(axis).wrapped(t.lo, t.hi).as_deref() {
            Some(&[(lo, hi)]) if self.period(axis).is_some_and(|p| t.hi - t.lo < p) => {
                Ivl::new(lo, hi)
            }
            _ => t,
        }
    }

    /// The ranges of the domain whose points are, copy for copy, the points of `t` along
    /// `axis` ([`ParamDomain::wrapped`](scx_num::domain::ParamDomain::wrapped)): along a
    /// direction with a period, a range on one other copy moved onto the domain, one across
    /// the cut as its two parts (the domain's end and its start), and one a period or more
    /// wide as the whole domain. A range on the domain, not finite, or of a direction with no
    /// period, is `t` alone.
    fn copies(&self, axis: ParamAxis, t: Ivl) -> Vec<Ivl> {
        if self.period(axis).is_none() || !t.is_finite() {
            return vec![t];
        }
        match self.param_domain(axis).wrapped(t.lo, t.hi) {
            Some(parts) => parts.into_iter().map(|(lo, hi)| Ivl::new(lo, hi)).collect(),
            None => vec![t],
        }
    }

    /// The partials `S^(a,b)`, `a + b <= N`, at every point of the box `uv`, which along a
    /// direction with a period may run across the cut or be a period or more wide (PF2736):
    /// the box read on the domain copy for copy (the part past the cut on the domain's
    /// start, a box a period or more wide as the whole domain), each such part cut at its
    /// knot lines and enclosed as [`NurbsSurface::partials_over`] encloses it, and the hull.
    ///
    /// Each interval holds that partial at every point of the box, as the surface there is
    /// the surface at the point a whole number of periods over. Values only: the surface
    /// closes across its cut to within its closure scale
    /// ([`NurbsSurface::with_period`]), not exactly, and with no continuity of the partials
    /// across it, so a mean-value form over a box that crosses the cut must not use these;
    /// [`NurbsSurface::partials_over`] refuses such a box. On the domain, or along a
    /// direction with no period, the same as [`NurbsSurface::partials_over`] with
    /// continuity 0.
    ///
    /// # Errors
    ///
    /// As [`NurbsSurface::partials_over`] with continuity 0: [`EnclosureCause::BoxOutside`]
    /// only for a range of a direction with no period not inside the domain.
    pub fn partials_over_copies<const N: usize>(
        &self,
        uv: [Ivl; 2],
        about: About<D>,
    ) -> Result<SurfaceJet<[Ivl; D], N>> {
        check_order::<N>()?;
        let parts = |axis: ParamAxis, t: Ivl| -> Result<Vec<(Ivl, usize)>> {
            let knots = self.knot_vector(axis);
            let mut out = Vec::new();
            for r in self.copies(axis, t) {
                out.extend(cuts(axis, knots, r, 0)?);
            }
            Ok(out)
        };
        let [u, v] = uv;
        let us = parts(ParamAxis::U, u)?;
        let vs = parts(ParamAxis::V, v)?;
        self.hull_of_parts(us.into_iter(), &vs.iter().copied(), about)
    }

    /// The hull of the enclosures of the parts `us` by `vs`, each `(range, span)`.
    fn hull_of_parts<const N: usize>(
        &self,
        us: impl Iterator<Item = (Ivl, usize)>,
        vs: &(impl Iterator<Item = (Ivl, usize)> + Clone),
        about: About<D>,
    ) -> Result<SurfaceJet<[Ivl; D], N>> {
        let mut out: Option<SurfaceJet<[Ivl; D], N>> = None;
        for (ur, ku) in us {
            for (vr, kv) in vs.clone() {
                let p = self.piece::<N>([ku, kv], [ur, vr], about)?;
                out = Some(match out {
                    None => p,
                    Some(h) => hull(&h, &p),
                });
            }
        }
        // Each direction has at least one part.
        out.ok_or(NurbsSurfaceError::Defect {
            why: "partials_over: a box with no part",
        })
    }

    /// [`NurbsSurface::partials_over`] over a box that may reach past the domain: the part
    /// inside is cut at its knot lines as there, and the parts past the domain are on the
    /// end pieces continued (the pieces a parameter outside the domain evaluates). A box
    /// inside the domain is enclosed as [`NurbsSurface::partials_over`] encloses it, and one
    /// inside one piece as [`NurbsSurface::partials_over_piece`] does.
    ///
    /// # Errors
    ///
    /// As [`NurbsSurface::partials_over`], but never [`EnclosureCause::BoxOutside`].
    pub fn partials_over_continued<const N: usize>(
        &self,
        uv: [Ivl; 2],
        continuity: usize,
        about: About<D>,
    ) -> Result<SurfaceJet<[Ivl; D], N>> {
        check_order::<N>()?;
        let parts = |axis: ParamAxis, t: Ivl| -> Result<Vec<(Ivl, usize)>> {
            check_range(axis, t)?;
            let knots = self.knot_vector(axis);
            let d = knots.domain();
            let (lo, hi) = (t.lo.clamp(d.min(), d.max()), t.hi.clamp(d.min(), d.max()));
            let mut out: Vec<(Ivl, usize)> =
                cuts(axis, knots, Ivl::new(lo, hi), continuity)?.collect();
            if let Some((r, _)) = out.first_mut() {
                *r = Ivl::new(t.lo, r.hi);
            }
            if let Some((r, _)) = out.last_mut() {
                *r = Ivl::new(r.lo, t.hi);
            }
            Ok(out)
        };
        let [u, v] = uv;
        let us = parts(ParamAxis::U, u)?;
        let vs = parts(ParamAxis::V, v)?;
        self.hull_of_parts(us.into_iter(), &vs.iter().copied(), about)
    }

    /// [`NurbsSurface::partials_over_piece`] after its checks.
    fn piece<const N: usize>(
        &self,
        span: [usize; 2],
        uv: [Ivl; 2],
        about: About<D>,
    ) -> Result<SurfaceJet<[Ivl; D], N>> {
        let at = uv.map(Ivl::mid);
        let key = BoxKey::new::<N>(span, at, point_at(uv, at), uv, about);
        let middles = self.middles();
        if let Some(kept) = middles.enclosure::<N>(&key) {
            return Ok(kept);
        }
        let (p, q) = (
            self.knot_vector(ParamAxis::U).degree(),
            self.knot_vector(ParamAxis::V).degree(),
        );
        let lay = Layout::new(p, q, D);
        let jet = scratch(lay.total, |buf| {
            self.piece_in::<N>(span, uv, about, lay, buf)
        })?;
        middles.keep_enclosure(key, &jet);
        Ok(jet)
    }

    /// The expansion of the piece on the spans `span` at the middle `m` of the box `uv`
    /// ([`Expansion`]): its partials over `uv`, and over any other box (`uv` grown, its
    /// middle), follow from it at the cost of the Taylor sums and the quotient alone. A
    /// direction `uv` is one point wide in holds the orders to `N` only, as
    /// [`NurbsSurface::partials_over_piece`] sums them there. `about` as there: with
    /// [`About::Middle`], the point added back is the surface's at `m`, for every box.
    ///
    /// [`Expansion::partials_over`] over `uv` is [`NurbsSurface::partials_over_piece`] over
    /// `uv`, bit for bit.
    ///
    /// Errors as [`NurbsSurface::partials_over_piece`] for the order, the spans and the
    /// box; the weights are proved positive per box, by [`Expansion::partials_over`].
    pub fn expansion<const N: usize>(
        &self,
        span: [usize; 2],
        uv: [Ivl; 2],
        about: About<D>,
    ) -> Result<Expansion<'_, D, N>> {
        check_order::<N>()?;
        for (axis, k) in AXES.into_iter().zip(span) {
            check_piece(axis, self.knot_vector(axis), k)?;
        }
        for (axis, t) in AXES.into_iter().zip(uv) {
            check_range(axis, t)?;
        }
        let lay = Layout::new(
            self.knot_vector(ParamAxis::U).degree(),
            self.knot_vector(ParamAxis::V).degree(),
            D,
        );
        let at = uv.map(Ivl::mid);
        let flat = point_at(uv, at);
        let mut hm = Table::zeros(lay.hm);
        let (o, add_back) = scratch(lay.bases(), |bases| {
            self.homogeneous::<N>(span, at, flat, about, lay, bases, hm.slice_mut(lay.hm))
        });
        Ok(Expansion {
            surface: self,
            lay,
            span,
            about,
            at,
            flat,
            hm,
            o,
            add_back,
        })
    }

    /// A2.3 in intervals: every derivative to the degree `p` of the `p + 1` basis functions
    /// of the direction `axis` that are not zero on its span `span`, at the point `x`; row
    /// `a` holds the `a`-th derivatives, in the net's order from `span - p`. Each interval
    /// holds the exact derivative at the double `x` (only rounding widens them), the
    /// enclosures' own bases ([`NurbsSurface::partials_over_piece`]), for a caller that
    /// sums them over a net of its own (the stored coordinates widened by their rounding,
    /// say).
    ///
    /// Errors with [`EnclosureCause::NotAPiece`] for a span that is not one and
    /// [`EnclosureCause::BoxNotFinite`] for an `x` that is not finite.
    pub fn basis_derivatives(&self, axis: ParamAxis, span: usize, x: f64) -> Result<Vec<Vec<Ivl>>> {
        let knots = self.knot_vector(axis);
        check_piece(axis, knots, span)?;
        check_range(axis, Ivl::from(x))?;
        let p = knots.degree();
        let w = p + 1;
        let mut ders = vec![IZ; w * w];
        let mut work = vec![IZ; w * w + 4 * w];
        ders_basis(
            knots.knots(),
            span,
            p,
            p,
            Ivl::from(x),
            &mut ders,
            &mut work,
        );
        Ok(ders.chunks_exact(w).map(<[Ivl]>::to_vec).collect())
    }

    /// The enclosure in the scratch `buf` (`lay.total` long, zero).
    ///
    /// # Why it encloses (the sums are the pin's, regrouped)
    ///
    /// The pin sums the homogeneous partials as `H^(a,b)(m) = Σ_i Σ_j (N_a,i N_b,j) P_ij`
    /// and the Taylor form as `Σ_i Σ_j H^(i,j) (du^(i-a)/(i-a)! dv^(j-b)/(j-b)!)`: a product
    /// of the two directions' factors for every term, `(p + 1)² (q + 1)²` of them for the
    /// partials. Both are tensor products, and here each is summed one direction at a time:
    ///
    /// - `H^(a,b)(m) = Σ_j N_b,j (Σ_i N_a,i P_ij)` (or `v` first when only `v` is one point
    ///   wide, see below), `(p + 1)(q + 1)(p + q + 2)` products per lane;
    /// - `A^(a,b) = Σ_i du^(i-a)/(i-a)! R_b,i` with `R_b,i = Σ_j H^(i,j) dv^(j-b)/(j-b)!`.
    ///
    /// The regrouping is distributivity, exact in the reals. Interval arithmetic rounded
    /// outward is inclusion isotone: an operation's interval holds the real result of any
    /// reals drawn from its operands. Every basis interval holds the exact basis derivative
    /// at the double `m` (A2.3 in intervals), every net entry is exact, and every power
    /// interval holds `(x - m)^k / k!` for every `x` of the box; so, for any `x` of the box,
    /// each sum's interval holds that sum's real value with those reals substituted, which is
    /// the exact partial at `x` (the Taylor series of a polynomial piece is finite). It is no
    /// wider than the pin's but for rounding: in exact interval arithmetic multiplication is
    /// associative and subdistributive (`x (y + z) ⊆ x y + x z`), so the factored sum lies
    /// inside the expanded one; with rounding, each form carries its own outward roundings
    /// (`|x| 2.3e-16 + 1e-300` per operation), so neither is a subset of the other bit for
    /// bit, and the bits are not the pin's.
    ///
    /// Two exact shortcuts. The factor of order 0 is the point 1, and a product by it is
    /// skipped (`1 x = x`). A direction of zero width about its own middle (`lo == hi == m`,
    /// an edge solve's box) has `x - m = 0` exactly at its one point: every Taylor term past
    /// order 0 in it is exactly zero and dropped, so only the orders `<= N` of `H` in that
    /// direction are summed, and that direction is summed first (the second sum then runs
    /// over `N + 1` orders, not `p + 1`). The interval product would have given each such
    /// term `[-1e-300, 1e-300]`-wide noise, never a real value.
    ///
    /// Nothing here needs `m` to be the box's middle, or in the box: the series is exact
    /// about any point, and the powers hold `(x - m)^k / k!` for every `x` of whatever box
    /// they are taken over. So `H` at one `m` ([`NurbsSurface::homogeneous`]) serves the
    /// Taylor sums ([`NurbsSurface::taylor`]) of any box, which is what an [`Expansion`]
    /// keeps; the dropped terms of a one-point direction need the box to be the point `m`
    /// there, and an expansion taken one point wide holds only the orders `<= N` there.
    fn piece_in<const N: usize>(
        &self,
        span: [usize; 2],
        uv: [Ivl; 2],
        about: About<D>,
        lay: Layout,
        buf: &mut [Ivl],
    ) -> Result<SurfaceJet<[Ivl; D], N>> {
        let (bases, rest) = buf.split_at_mut(lay.bases());
        let (hm, pows) = rest.split_at_mut(lay.hm);
        let at = uv.map(Ivl::mid);
        let flat = point_at(uv, at);
        let (o, add_back) = self.homogeneous::<N>(span, at, flat, about, lay, bases, hm);
        self.taylor::<N>(lay, hm, at, flat, uv, (o, add_back), bases, pows)
    }

    /// `H^(a,b)(m)` at `at` into `hm` (`lay.hm` long, zero), before any point is subtracted
    /// ([`NurbsSurface::homogeneous`]); `bases` (`lay.bases()` long, zero) is scratch. A
    /// polynomial surface sums its weight at `(0, 0)` only for `middle`.
    #[allow(
        clippy::too_many_arguments,
        reason = "the two halves of one enclosure share its scratch"
    )]
    fn sums<const N: usize>(
        &self,
        [ku, kv]: [usize; 2],
        [um, vm]: [f64; 2],
        [flat_u, flat_v]: [bool; 2],
        middle: bool,
        lay: Layout,
        bases: &mut [Ivl],
        hm: &mut [Ivl],
    ) {
        let (p, q) = (lay.p, lay.q);
        let (nu, rest) = bases.split_at_mut(lay.nu);
        let (nv, work) = rest.split_at_mut(lay.nv);
        // The orders of `H` the Taylor sum reads: every one across a box, `N` along a point.
        let ou = if flat_u { p.min(N) } else { p };
        let ov = if flat_v { q.min(N) } else { q };

        // The bases to those orders only: the rows past them are never read. `work` is not
        // cleared between the two: `ders_basis` writes every slot it reads.
        ders_basis(self.knots(ParamAxis::U), ku, p, ou, Ivl::from(um), nu, work);
        ders_basis(self.knots(ParamAxis::V), kv, q, ov, Ivl::from(vm), nv, work);

        // H^(a,b)(m), a <= ou, b <= ov, each coordinate then the weight: `hm[(a (q + 1) + b)
        // (D + 1) + e]`, summed one direction at a time (`work` is free after the bases).
        let st = D + 1;
        let rational = self.weighted_points().zip(self.weights());
        let want_w = |a: usize, b: usize| rational.is_some() || (middle && a == 0 && b == 0);
        let net = |i: usize, j: usize| {
            let (row, col) = (ku + i - p, kv + j - q);
            let (point, w) = match rational {
                Some((wp, wn)) => (wp.get(row, col), wn.get(row, col).copied()),
                None => (self.points().get(row, col), Some(1.0)),
            };
            (
                point.copied().unwrap_or([f64::NAN; D]),
                w.unwrap_or(f64::NAN),
            )
        };
        // The point-wide direction first, where one is: its sum then runs over `N + 1` orders,
        // not `p + 1`. Chosen by the box alone, never by `N`, so a lower order gives the same
        // bits for the partials it has.
        let u_first = flat_u || !flat_v;
        let (first, second) = if u_first {
            (
                Dir {
                    n: nu,
                    deg: p,
                    orders: ou,
                },
                Dir {
                    n: nv,
                    deg: q,
                    orders: ov,
                },
            )
        } else {
            (
                Dir {
                    n: nv,
                    deg: q,
                    orders: ov,
                },
                Dir {
                    n: nu,
                    deg: p,
                    orders: ou,
                },
            )
        };
        // `(f, s)`: an index or order in the first direction, then the second, as `(u, v)`.
        let uv_of = |f: usize, s: usize| if u_first { (f, s) } else { (s, f) };
        let t = work.get_mut(..(first.orders + 1) * st).unwrap_or_default();
        for s in 0..=second.deg {
            // t[fa] = Σ_f N_fa,f P(f, s), each lane: exact net entries, point products. Each
            // net entry is read once for every order `fa`; each `t[fa]` still takes its terms
            // in the order of `f`, so the sums are the same bits.
            t.fill(IZ);
            for f in 0..=first.deg {
                let (i, j) = uv_of(f, s);
                let (point, w) = net(i, j);
                for fa in 0..=first.orders {
                    let ta = t.get_mut(fa * st..(fa + 1) * st).unwrap_or_default();
                    let w_too = want_w(fa, 0) || want_w(0, fa);
                    let n = get(first.n, fa * (first.deg + 1) + f);
                    let (tx, tw) = ta.split_at_mut(D);
                    for (te, &x) in tx.iter_mut().zip(&point) {
                        *te = *te + n.times_point(x);
                    }
                    if w_too && let Some(te) = tw.first_mut() {
                        *te = *te + n.times_point(w);
                    }
                }
            }
            // H(fa, sb) += N_sb,s t[fa].
            for sb in 0..=second.orders {
                let n = get(second.n, sb * (second.deg + 1) + s);
                for fa in 0..=first.orders {
                    let (a, b) = uv_of(fa, sb);
                    let at = (a * (q + 1) + b) * st;
                    let (Some(h), Some(ta)) =
                        (hm.get_mut(at..at + st), t.get(fa * st..(fa + 1) * st))
                    else {
                        continue;
                    };
                    let (hx, hw) = h.split_at_mut(D);
                    for (he, &x) in hx.iter_mut().zip(ta) {
                        *he = *he + n * x;
                    }
                    if want_w(a, b)
                        && let (Some(he), Some(&x)) = (hw.first_mut(), ta.get(D))
                    {
                        *he = *he + n * x;
                    }
                }
            }
        }
    }

    /// `H^(a,b)(m)` at `at` into `hm` (`lay.hm` long, zero), less `o w` where `about` names
    /// a point `o`; `bases` (`lay.bases()` long, zero) is scratch. The orders summed are every
    /// one in a direction across a box, `N` in one `flat` (one point wide at `at`). The point
    /// subtracted, and whether it is added back.
    ///
    /// The sums before the point is subtracted ([`NurbsSurface::sums`]) are read from the
    /// surface's [`Middles`] where they hold them, and kept there otherwise: they read the
    /// net, the spans, the middle's bits, the orders, the direction summed first and whether
    /// a polynomial's weight is summed, all in the key, so a table kept is the one summed
    /// afresh, bit for bit.
    #[allow(
        clippy::too_many_arguments,
        reason = "the two halves of one enclosure share its scratch"
    )]
    fn homogeneous<const N: usize>(
        &self,
        span: [usize; 2],
        at: [f64; 2],
        flat: [bool; 2],
        about: About<D>,
        lay: Layout,
        bases: &mut [Ivl],
        hm: &mut [Ivl],
    ) -> (Option<[f64; D]>, bool) {
        let (p, q) = (lay.p, lay.q);
        let [flat_u, flat_v] = flat;
        // The orders of `H` the Taylor sum reads: every one across a box, `N` along a point.
        let ou = if flat_u { p.min(N) } else { p };
        let ov = if flat_v { q.min(N) } else { q };
        let st = D + 1;
        let rational = self.weighted_points().zip(self.weights());
        // A polynomial surface's weight sum is needed only for the middle's point.
        let middle = matches!(about, About::Middle);
        let key = MiddleKey {
            span,
            at: at.map(f64::to_bits),
            orders: [ou, ov],
            flat,
            weight: rational.is_none() && middle,
        };
        let middles = self.middles();
        if !middles.read(&key, hm) {
            self.sums::<N>(span, at, flat, middle, lay, bases, hm);
            middles.keep(key, hm);
        }

        // The point the quotient is taken about, and whether it is added back.
        let (o, add_back) = match about {
            About::Origin => (None, false),
            About::Point(o) => (Some(o), false),
            About::Middle => {
                let w = get(hm, D).mid();
                let o: [f64; D] = core::array::from_fn(|e| get(hm, e).mid() / w);
                let finite = o.iter().all(|x| x.is_finite());
                (finite.then_some(o), finite)
            }
        };
        if let Some(o) = o {
            if rational.is_some() {
                // (A - o w): the homogeneous form of S - o, every partial summed.
                for a in 0..=ou {
                    for b in 0..=ov {
                        let at = (a * (q + 1) + b) * st;
                        let Some(h) = hm.get_mut(at..at + st) else {
                            continue;
                        };
                        let (hx, hw) = h.split_at_mut(D);
                        let w = hw.first().copied().unwrap_or_default();
                        for (he, &oe) in hx.iter_mut().zip(&o) {
                            *he = *he - Ivl::from(oe) * w;
                        }
                    }
                }
            } else {
                // A polynomial's weight is 1: S - o moves only the point.
                for (he, &oe) in hm.iter_mut().zip(&o) {
                    *he = *he - Ivl::from(oe);
                }
            }
        }

        (o, add_back)
    }

    /// The partials over the box `[u, v]` from `hm`, the expansion at `[um, vm]` that
    /// [`NurbsSurface::homogeneous`] took (`flat` as it was given), by the Taylor form and the
    /// quotient; `o` the point subtracted and whether it is added back. `work` holds `(p +
    /// 1)(D + 1)` and `pows` `p + q + 2`. A direction the box is one point wide in at the
    /// expansion's point (`flat` or not) takes no Taylor term past order 0 in it.
    #[allow(
        clippy::too_many_arguments,
        reason = "the two halves of one enclosure share its scratch"
    )]
    fn taylor<const N: usize>(
        &self,
        lay: Layout,
        hm: &[Ivl],
        [um, vm]: [f64; 2],
        [flat_u, flat_v]: [bool; 2],
        [u, v]: [Ivl; 2],
        (o, add_back): (Option<[f64; D]>, bool),
        work: &mut [Ivl],
        pows: &mut [Ivl],
    ) -> Result<SurfaceJet<[Ivl; D], N>> {
        let (p, q) = (lay.p, lay.q);
        let st = D + 1;
        let rational = self.is_rational();
        // The orders of `H` held: every one across a box, `N` along a point.
        let ou = if flat_u { p.min(N) } else { p };
        let ov = if flat_v { q.min(N) } else { q };
        // A direction one point wide at the expansion's point: `x - m` is exactly 0 on it.
        let [point_u, point_v] = point_at([u, v], [um, vm]);
        let (pu, pv) = pows.split_at_mut(p + 1);

        // The Taylor factors (x - m)^i / i!, across a box only.
        if !point_u {
            powers(pu, u - Ivl::from(um));
        }
        if !point_v {
            powers(pv, v - Ivl::from(vm));
        }

        // The homogeneous partials over the box: A^(a,b) and w^(a,b), by R_b,i = Σ_j H^(i,j)
        // dv^(j-b)/(j-b)! (in `work`), then Σ_i du^(i-a)/(i-a)! R_b,i. Past a degree, 0.
        let mut av: SurfaceJet<[Ivl; D], N> = SurfaceJet::from_fn(|_, _| [IZ; D]);
        let mut wv: SurfaceJet<Ivl, N> = SurfaceJet::from_fn(|_, _| IZ);
        let lanes = if rational { st } else { D };
        let r = work.get_mut(..(ou + 1) * st).unwrap_or_default();
        for b in 0..=N.min(ov) {
            for i in 0..=ou {
                let row = (i * (q + 1)) * st;
                for e in 0..lanes {
                    let mut x = get(hm, row + b * st + e);
                    if !point_v {
                        for j in b + 1..=q {
                            x = x + get(hm, row + j * st + e) * get(pv, j - b);
                        }
                    }
                    if let Some(y) = r.get_mut(i * st + e) {
                        *y = x;
                    }
                }
            }
            for a in 0..=(N - b).min(ou) {
                let mut h = [IZ; D];
                let mut hw = IZ;
                for e in 0..lanes {
                    let mut x = get(r, a * st + e);
                    if !point_u {
                        for i in a + 1..=p {
                            x = x + get(r, i * st + e) * get(pu, i - a);
                        }
                    }
                    match h.get_mut(e) {
                        Some(y) => *y = x,
                        None => hw = x,
                    }
                }
                if let (Some(e), Some(ew)) = (av.get_mut(a, b), wv.get_mut(a, b)) {
                    *e = h;
                    *ew = hw;
                }
            }
        }

        let mut out = if rational {
            quotient(&av, &wv, [ou, ov])?
        } else {
            av
        };
        if let (true, Some(o), Some(pt)) = (add_back, o, out.get_mut(0, 0)) {
            // S = (S - o) + o, rounded outward.
            for (x, &oe) in pt.iter_mut().zip(&o) {
                *x = *x + Ivl::from(oe);
            }
        }
        Ok(out)
    }
}

/// The homogeneous partials `H^(a,b)(m)` of one polynomial piece at one point `m` (less
/// `o w` for the point `o` it is taken about): the larger part of an enclosure's work, which
/// [`NurbsSurface::expansion`] does once, so the partials over several boxes about one
/// point (a box, the box grown, its middle: a Krawczyk test's three) share it.
///
/// The Taylor series of a polynomial piece about any point is finite and exact, so the
/// partials over any box follow from it (each interval holds the partial at every point of
/// the box, as [`NurbsSurface::partials_over_piece`]'s do); they are narrowest over a box
/// about `m`. A direction the expansion was taken one point wide in holds the orders to `N`
/// only, so a box must be that point there.
#[derive(Debug, Clone)]
pub struct Expansion<'s, const D: usize, const N: usize> {
    surface: &'s NurbsSurface<D>,
    lay: Layout,
    /// The piece's spans.
    span: [usize; 2],
    /// The point taken about, as asked.
    about: About<D>,
    /// `m`.
    at: [f64; 2],
    /// The directions the expansion is one point wide in.
    flat: [bool; 2],
    /// `H^(a,b)(m)` less `o w`, as [`NurbsSurface::homogeneous`] lays it out.
    hm: Table,
    /// The point subtracted.
    o: Option<[f64; D]>,
    /// Whether `o` is added back to the point.
    add_back: bool,
}

impl<const D: usize, const N: usize> Expansion<'_, D, N> {
    /// The point `m` the expansion is taken at, `[u, v]`.
    #[must_use]
    pub const fn at(&self) -> [f64; 2] {
        self.at
    }

    /// The homogeneous partial `H^(a,b)(m)` of the piece at the expansion's point `m`, not
    /// divided by `a! b!`: the coordinates (less `o w` where the expansion was taken about a
    /// point `o`) and the weight. Each interval holds the exact partial at `m` (A2.3's basis
    /// derivatives at the double `m` in intervals, the net exact). A polynomial surface's
    /// weight is exactly 1 at `(0, 0)` and 0 elsewhere.
    ///
    /// `None` for an order past the degree in a direction, or past `N` in a direction the
    /// expansion is one point wide in (it holds those orders only).
    #[must_use]
    pub fn homogeneous(&self, a: usize, b: usize) -> Option<([Ivl; D], Ivl)> {
        let held = |deg: usize, flat: bool| if flat { deg.min(N) } else { deg };
        let [flat_u, flat_v] = self.flat;
        if a > held(self.lay.p, flat_u) || b > held(self.lay.q, flat_v) {
            return None;
        }
        let st = D + 1;
        let at = (a * (self.lay.q + 1) + b) * st;
        let h = self.hm.slice(self.lay.hm).get(at..at + st)?;
        let x: [Ivl; D] = core::array::from_fn(|e| get(h, e));
        let w = if self.surface.is_rational() {
            get(h, D)
        } else if a == 0 && b == 0 {
            Ivl::from(1.0)
        } else {
            IZ
        };
        Some((x, w))
    }

    /// The partials `S^(a,b)`, `a + b <= N`, of the piece over the box `uv`, enclosed by the
    /// Taylor form about the expansion's point (any box: the form is exact for a
    /// polynomial). A range one point wide at `m` takes no Taylor term past order 0.
    ///
    /// Errors, u before v, with [`EnclosureCause::BoxNotFinite`] for a range whose ends are
    /// not finite and in order and [`EnclosureCause::OffExpansion`] for a range that is not
    /// the point `m` in a direction the expansion is one point wide in; then with
    /// [`EnclosureCause::WeightsNotPositive`] as [`NurbsSurface::partials_over_piece`].
    pub fn partials_over(&self, uv: [Ivl; 2]) -> Result<SurfaceJet<[Ivl; D], N>> {
        let point = point_at(uv, self.at);
        for (((axis, t), at), (flat, point)) in AXES
            .into_iter()
            .zip(uv)
            .zip(self.at)
            .zip(self.flat.into_iter().zip(point))
        {
            check_range(axis, t)?;
            if flat && !point {
                return Err(NurbsSurfaceError::Enclosure(EnclosureCause::OffExpansion {
                    axis,
                    range: [t.lo, t.hi],
                    at,
                }));
            }
        }
        let key = BoxKey::new::<N>(self.span, self.at, self.flat, uv, self.about);
        let middles = self.surface.middles();
        if let Some(kept) = middles.enclosure::<N>(&key) {
            return Ok(kept);
        }
        let lay = self.lay;
        let jet = scratch(lay.work + lay.p + lay.q + 2, |buf| {
            let (work, pows) = buf.split_at_mut(lay.work);
            self.surface.taylor::<N>(
                lay,
                self.hm.slice(lay.hm),
                self.at,
                self.flat,
                uv,
                (self.o, self.add_back),
                work,
                pows,
            )
        })?;
        middles.keep_enclosure(key, &jet);
        Ok(jet)
    }
}

/// The homogeneous partials `H^(a,b)` at the middles of the boxes a surface's enclosures
/// took, before any point is subtracted, by piece and middle: the pin's `MiddleMemo`
/// (`geom::nurbs_enclosure`, `partials_over_piece_memo`), held by the surface
/// ([`NurbsSurface::middles`]) rather than by a thread. A solve encloses one box at its
/// middle and over itself, and again in later passes (a rim's trace, a survey's edges, a
/// march's certificate), all about one middle; the sums are the larger part of an
/// enclosure's work, and here they are taken once per middle.
///
/// A table read from here is the one [`NurbsSurface::sums`] would write again, bit for bit:
/// the sums read only the net (a surface's net never changes, and a clone that shares the
/// memo has the same net), the spans, the middle's bits, the orders summed, which direction
/// is summed first (by which is one point wide) and whether a polynomial surface sums its
/// weight, and each of these is in the key. So an enclosure is the same with the memo or
/// without it, and what is decided with it is unchanged.
///
/// It holds as well the enclosures themselves, by box (SD361 slice 2, beyond the pin, which
/// keeps only the middles): the Taylor sums and the quotient over a box read the table at the
/// middle and the box's bits alone, so a box asked again (a solve's box enclosed again by a
/// later pass, about the same middle) reads the jet it gave before, bit for bit ([`BoxKey`]).
///
/// Past [`MIDDLES_CAP`] tables, or [`BOXES_CAP`] enclosures, that half of the memo is emptied
/// and starts again (the pin's policy, and its bound for the middles); nothing iterates the
/// maps, so their order reaches no result (and their hash is the fixed one, `FixedState`).
/// The maps sit behind an uncontended lock so the surface stays `Sync`; a held lock sums
/// afresh and keeps nothing.
#[derive(Debug, Default)]
pub(crate) struct Middles<const D: usize> {
    held: Mutex<Held<D>>,
}

/// The tables a [`Middles`] holds: each key's start in one buffer, every table of a surface
/// the same length (its degrees' and dimension's), so keeping one moves no other and
/// emptying the memo keeps the buffer; and the enclosures likewise, each `D` intervals for
/// each partial of its order ([`BoxKey`]).
#[derive(Debug, Default)]
struct Held<const D: usize> {
    at: HashMap<MiddleKey, usize, FixedState>,
    tables: Vec<Ivl>,
    boxes: HashMap<BoxKey<D>, usize, FixedState>,
    jets: Vec<Ivl>,
}

/// What [`NurbsSurface::taylor`] and the quotient read besides the net, for one box: the
/// middle's key's parts (the spans, the middle's bits, which directions are one point wide
/// there; the orders follow from these and `N`), the box's bits, the order `N` and the point
/// taken about, as asked (a [`About::Middle`] point is the surface's at the middle, so it
/// follows from the rest). [`NurbsSurface::partials_over_piece`] over a box and
/// [`Expansion::partials_over`] over a box about the same middle are the same sums, bit for
/// bit, so they share a key.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct BoxKey<const D: usize> {
    /// The piece's spans, u then v.
    span: [usize; 2],
    /// The middle's bits, u then v.
    at: [u64; 2],
    /// The directions one point wide at the middle.
    flat: [bool; 2],
    /// The box's bits: u's ends, then v's.
    uv: [u64; 4],
    /// The highest order enclosed, `N`.
    order: usize,
    /// The point taken about: 0 the origin, 1 a point (`o`'s bits), 2 the middle.
    about: (u8, [u64; D]),
}

impl<const D: usize> BoxKey<D> {
    fn new<const N: usize>(
        span: [usize; 2],
        at: [f64; 2],
        flat: [bool; 2],
        [u, v]: [Ivl; 2],
        about: About<D>,
    ) -> Self {
        let about = match about {
            About::Origin => (0, [0; D]),
            About::Point(o) => (1, o.map(f64::to_bits)),
            About::Middle => (2, [0; D]),
        };
        Self {
            span,
            at: at.map(f64::to_bits),
            flat,
            uv: [u.lo, u.hi, v.lo, v.hi].map(f64::to_bits),
            order: N,
            about,
        }
    }
}

/// The partials of a jet of order `N`, `a + b <= N`, `(N + 1)(N + 2) / 2` of them.
const fn partials(n: usize) -> usize {
    (n + 1) * (n + 2) / 2
}

/// What [`NurbsSurface::sums`] reads besides the net ([`Middles`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct MiddleKey {
    /// The piece's spans, u then v.
    span: [usize; 2],
    /// The middle's bits, u then v.
    at: [u64; 2],
    /// The highest order summed in u and in v.
    orders: [usize; 2],
    /// The directions one point wide at the middle (which sets the direction summed first).
    flat: [bool; 2],
    /// A polynomial surface's weight summed at `(0, 0)` ([`About::Middle`]).
    weight: bool,
}

/// The most tables a [`Middles`] holds: the pin's `MIDDLE_MEMO_CAP`, `1 << 11` (a
/// biquadratic piece's table in three dimensions is 576 bytes, a bicubic one's 1 KiB).
const MIDDLES_CAP: usize = 1 << 11;

/// The most enclosures a [`Middles`] holds (SD361 slice 2, beyond the pin, so not the pin's
/// cap): a bound on memory, not a tolerance. Measured on `rod_into_thread`: a box is asked
/// again mostly after many others, so the pin's `1 << 11` emptied the memo before the second
/// ask on seam 3 (6% of asks read, against 49% with no bound) and cost more than it saved;
/// `1 << 16` reads as many as no bound on seams 0 and 3 (73% and 49%), about 30 MB at most
/// per surface for the biquadratic thread wall's jets to order 2.
const BOXES_CAP: usize = 1 << 16;

impl<const D: usize> Middles<D> {
    /// Copies the table kept for `key` into `hm`; `false` when none is kept (or the lock is
    /// held), and `hm` is untouched.
    fn read(&self, key: &MiddleKey, hm: &mut [Ivl]) -> bool {
        let Ok(held) = self.held.try_lock() else {
            return false;
        };
        let table = held
            .at
            .get(key)
            .and_then(|&at| held.tables.get(at..at + hm.len()));
        match table {
            Some(t) => {
                hm.copy_from_slice(t);
                true
            }
            None => false,
        }
    }

    /// Keeps `hm` for `key`, the memo emptied first when it holds [`MIDDLES_CAP`].
    fn keep(&self, key: MiddleKey, hm: &[Ivl]) {
        if let Ok(mut held) = self.held.try_lock() {
            if held.at.len() >= MIDDLES_CAP {
                held.at.clear();
                held.tables.clear();
            }
            let at = held.tables.len();
            held.tables.extend_from_slice(hm);
            held.at.insert(key, at);
        }
    }

    /// The enclosure kept for `key`, a box's of order `N`; `None` when none is kept (or the
    /// lock is held).
    fn enclosure<const N: usize>(&self, key: &BoxKey<D>) -> Option<SurfaceJet<[Ivl; D], N>> {
        let held = self.held.try_lock().ok()?;
        let at = *held.boxes.get(key)?;
        let kept = held.jets.get(at..at + partials(N) * D)?;
        // Laid out a by a, each b from 0 ([`Middles::keep_enclosure`]). The slots past `N`
        // are 0, as [`NurbsSurface::taylor`] and [`quotient`] leave them, so the jet is the
        // one kept in every bit it holds.
        let mut jet: SurfaceJet<[Ivl; D], N> = SurfaceJet::from_fn(|_, _| [IZ; D]);
        let mut k = 0;
        for a in 0..=N {
            for b in 0..=N - a {
                if let Some(x) = jet.get_mut(a, b) {
                    *x = core::array::from_fn(|e| get(kept, k + e));
                }
                k += D;
            }
        }
        Some(jet)
    }

    /// Keeps `jet` for `key`, the enclosures emptied first when they number [`BOXES_CAP`].
    fn keep_enclosure<const N: usize>(&self, key: BoxKey<D>, jet: &SurfaceJet<[Ivl; D], N>) {
        if let Ok(mut held) = self.held.try_lock() {
            if held.boxes.len() >= BOXES_CAP {
                held.boxes.clear();
                held.jets.clear();
            }
            let at = held.jets.len();
            for a in 0..=N {
                for b in 0..=N - a {
                    let x = jet.get(a, b).unwrap_or([IZ; D]);
                    held.jets.extend_from_slice(&x);
                }
            }
            held.boxes.insert(key, at);
        }
    }
}

/// The homogeneous partials an [`Expansion`] holds: inline up to a bicubic piece in three
/// dimensions (64 entries), on the heap past it.
#[derive(Debug, Clone)]
#[allow(
    clippy::large_enum_variant,
    reason = "inline is the common case: one expansion per solver box, no allocation"
)]
enum Table {
    Inline([Ivl; TABLE]),
    Heap(Vec<Ivl>),
}

/// A bicubic piece's homogeneous partials in three dimensions: `4 x 4 x 4`.
const TABLE: usize = 64;

impl Table {
    fn zeros(n: usize) -> Self {
        if n <= TABLE {
            Self::Inline([IZ; TABLE])
        } else {
            Self::Heap(vec![IZ; n])
        }
    }

    fn slice(&self, n: usize) -> &[Ivl] {
        match self {
            Self::Inline(a) => a.get(..n).unwrap_or_default(),
            Self::Heap(v) => v,
        }
    }

    fn slice_mut(&mut self, n: usize) -> &mut [Ivl] {
        match self {
            Self::Inline(a) => a.get_mut(..n).unwrap_or_default(),
            Self::Heap(v) => v,
        }
    }
}

/// `f` over `n` zero intervals of scratch: on the stack up to [`STACK`], on the heap past
/// it. The scratch is zeroed whole, so the smallest tier that holds `n` is taken: the
/// smaller ones are a third of the work for a bicubic surface in three dimensions (136
/// entries for an enclosure, 40 for an expansion's Taylor sums) that most callers meet.
fn scratch<R>(n: usize, f: impl FnOnce(&mut [Ivl]) -> R) -> R {
    if n <= TINY {
        let mut buf = [IZ; TINY];
        f(buf.get_mut(..n).unwrap_or_default())
    } else if n <= MID {
        let mut buf = [IZ; MID];
        f(buf.get_mut(..n).unwrap_or_default())
    } else if n <= SMALL {
        let mut buf = [IZ; SMALL];
        f(buf.get_mut(..n).unwrap_or_default())
    } else if n <= STACK {
        let mut buf = [IZ; STACK];
        f(buf.get_mut(..n).unwrap_or_default())
    } else {
        let mut buf = vec![IZ; n];
        f(&mut buf)
    }
}

/// One direction's part of the net sum: its basis derivatives (row `a` the `a`-th, `deg +
/// 1` wide), its degree, and the highest order of `H` summed in it.
struct Dir<'a> {
    n: &'a [Ivl],
    deg: usize,
    orders: usize,
}

/// The two directions, for the checks in order.
const AXES: [ParamAxis; 2] = [ParamAxis::U, ParamAxis::V];

/// The order `N` is one the binomials and the basis derivatives hold exactly.
fn check_order<const N: usize>() -> Result<()> {
    if N > MAX_ORDER {
        return Err(NurbsSurfaceError::Basis {
            axis: ParamAxis::U,
            cause: NurbsError::DerivativeOrder {
                order: N,
                max: MAX_ORDER,
            },
        });
    }
    Ok(())
}

/// `span` is a non-empty span of `knots`, `p <= span < count`.
fn check_piece(axis: ParamAxis, knots: &KnotVector, span: usize) -> Result<()> {
    let k = knots.knots();
    let inside = span >= knots.degree() && span < knots.point_count();
    let open = matches!((k.get(span), k.get(span + 1)), (Some(a), Some(b)) if a < b);
    if inside && open {
        Ok(())
    } else {
        Err(NurbsSurfaceError::Enclosure(EnclosureCause::NotAPiece {
            axis,
            span,
        }))
    }
}

/// The range's ends are finite and in order.
fn check_range(axis: ParamAxis, t: Ivl) -> Result<()> {
    if t.is_finite() {
        Ok(())
    } else {
        Err(NurbsSurfaceError::Enclosure(EnclosureCause::BoxNotFinite {
            axis,
            range: [t.lo, t.hi],
        }))
    }
}

/// The parts of the range `t` of `axis` between the knots strictly inside it, each with the
/// span whose closed interval holds it, after the checks [`NurbsSurface::partials_over`]
/// names.
pub(crate) fn cuts(
    axis: ParamAxis,
    knots: &KnotVector,
    t: Ivl,
    continuity: usize,
) -> Result<Cuts<'_>> {
    check_range(axis, t)?;
    let domain = knots.domain();
    let (low, high) = (domain.min(), domain.max());
    if !(t.lo >= low && t.hi <= high) {
        return Err(NurbsSurfaceError::Enclosure(EnclosureCause::BoxOutside {
            axis,
            range: [t.lo, t.hi],
            domain: [low, high],
        }));
    }
    let k = knots.knots();
    let inner = k
        .get(k.partition_point(|&x| x <= t.lo)..k.partition_point(|&x| x < t.hi))
        .unwrap_or_default();
    let p = knots.degree();
    // `breakpoints` would walk the whole vector; the knots inside are a slice of it.
    let mut prev = f64::NAN;
    for &x in inner {
        if x != prev {
            let has = p.saturating_sub(knots.multiplicity(x));
            if has < continuity {
                return Err(NurbsSurfaceError::Enclosure(
                    EnclosureCause::BelowContinuity {
                        axis,
                        knot: x,
                        continuity: has,
                        needed: continuity,
                    },
                ));
            }
        }
        prev = x;
    }
    // A point on a knot strictly inside the domain lies in both spans' closed intervals.
    let both = t.lo == t.hi && low < t.lo && t.lo < high && knots.multiplicity(t.lo) > 0;
    let below = both.then(|| span(knots, t.lo, Approach::Below));
    Ok(Cuts {
        knots,
        inner,
        at: t.lo,
        hi: t.hi,
        below,
        done: false,
    })
}

/// The span of a finite `t` inside the domain on `side`.
fn span(knots: &KnotVector, t: f64, side: Approach) -> usize {
    // `t` is finite (checked), so `span` cannot fail; the first span otherwise, which a
    // checked `t` never reaches.
    knots.span(t, side).unwrap_or_else(|_| knots.degree())
}

/// The parts of a range, in order: `([a, b], span)`.
#[derive(Clone)]
pub(crate) struct Cuts<'a> {
    /// The knot vector.
    knots: &'a KnotVector,
    /// The knots strictly inside the range not yet passed.
    inner: &'a [f64],
    /// The start of the next part.
    at: f64,
    /// The range's end.
    hi: f64,
    /// For a point on an inner knot: the span before it, the first part's.
    below: Option<usize>,
    /// The last part has been returned.
    done: bool,
}

impl Iterator for Cuts<'_> {
    type Item = (Ivl, usize);

    fn next(&mut self) -> Option<(Ivl, usize)> {
        if let Some(k) = self.below.take() {
            return Some((Ivl::new(self.at, self.at), k));
        }
        if self.done {
            return None;
        }
        let passed = self.inner.partition_point(|&x| x <= self.at);
        self.inner = self.inner.get(passed..).unwrap_or_default();
        let b = if let Some(&x) = self.inner.first() {
            x
        } else {
            self.done = true;
            self.hi
        };
        let a = self.at;
        self.at = b;
        // The start picks the span to its right (a part one ulp wide may end on the next
        // knot, so its middle is no guide).
        Some((Ivl::new(a, b), span(self.knots, a, Approach::Above)))
    }
}

/// The hull of two enclosures.
fn hull<const D: usize, const N: usize>(
    h: &SurfaceJet<[Ivl; D], N>,
    p: &SurfaceJet<[Ivl; D], N>,
) -> SurfaceJet<[Ivl; D], N> {
    SurfaceJet::from_fn(|a, b| match (h.get(a, b), p.get(a, b)) {
        (Some(x), Some(y)) => core::array::from_fn(|e| get(&x, e).hull(get(&y, e))),
        _ => [IZ; D],
    })
}

/// The quotient rule (A4.4) in intervals, in the pin's order: `S^(a,b) = (A^(a,b) -
/// Σ_{(i,j) ≠ (0,0)} C(a,i) C(b,j) w^(i,j) S^(a-i,b-j)) / w^(0,0)`, with `i <= ou` and
/// `j <= ov`, the orders `wv` holds (SD3).
///
/// Past them `w^(i,j)` is exactly 0 (a polynomial piece's partial past its degree, or a
/// point-wide direction's Taylor terms), and the pin's interval product with `[0, 0]` only
/// widened its sum by rounding. So the entries whose terms all lie inside (`a <= ou`, `b <=
/// ov`) are the pin-order bits, and the others hold the same truth in a narrower interval;
/// for `N = 4` on a degree (2, 1) rational piece it leaves out 20 of the 55 terms (a fifth
/// of an enclosure's instructions).
fn quotient<const D: usize, const N: usize>(
    av: &SurfaceJet<[Ivl; D], N>,
    wv: &SurfaceJet<Ivl, N>,
    [ou, ov]: [usize; 2],
) -> Result<SurfaceJet<[Ivl; D], N>> {
    let w00 = wv.point();
    // NaN is not proved positive either.
    if w00.lo.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return Err(NurbsSurfaceError::Enclosure(
            EnclosureCause::WeightsNotPositive { weight: w00 },
        ));
    }
    // `x / w00` is `x * [1 / w00.hi, 1 / w00.lo]` rounded outward (`Ivl`'s division), the
    // same bits with the reciprocal taken once.
    let recip = Ivl::checked(1.0 / w00.hi, 1.0 / w00.lo);
    let mut out: SurfaceJet<[Ivl; D], N> = SurfaceJet::from_fn(|_, _| [IZ; D]);
    for a in 0..=N {
        for b in 0..=N - a {
            let mut v = av.get(a, b).unwrap_or([IZ; D]);
            // The binomials are exact: `C(a, i) C(b, j) <= C(31, 15)` for `a + b <= 31`.
            let mut cka = 1.0_f64;
            for i in 0..=a {
                if i > 0 {
                    cka = cka * (a - i + 1) as f64 / i as f64;
                }
                let mut cbj = 1.0_f64;
                for j in 0..=b {
                    if j > 0 {
                        cbj = cbj * (b - j + 1) as f64 / j as f64;
                    }
                    if (i == 0 && j == 0) || i > ou || j > ov {
                        continue;
                    }
                    let c = Ivl::from(cka * cbj) * wv.get(i, j).unwrap_or(IZ);
                    let s = out.get(a - i, b - j).unwrap_or([IZ; D]);
                    for (ve, &se) in v.iter_mut().zip(&s) {
                        *ve = *ve - c * se;
                    }
                }
            }
            if let Some(e) = out.get_mut(a, b) {
                *e = v.map(|x| x * recip);
            }
        }
    }
    Ok(out)
}

/// `out[i] = out[i - 1] d / i`, `out[0] = 1`, in the pin's order.
fn powers(out: &mut [Ivl], d: Ivl) {
    let mut prev = Ivl::from(1.0);
    for (i, x) in out.iter_mut().enumerate() {
        if i > 0 {
            prev = prev * d * (Ivl::from(1.0) / Ivl::from(i as f64));
        }
        *x = prev;
    }
}

/// Whether each range of `uv` is the one point `at` of its direction.
fn point_at(uv: [Ivl; 2], at: [f64; 2]) -> [bool; 2] {
    let [u, v] = uv;
    let [um, vm] = at;
    [u.lo == um && u.hi == um, v.lo == vm && v.hi == vm]
}

/// `s[i]`, 0 outside.
fn get(s: &[Ivl], i: usize) -> Ivl {
    s.get(i).copied().unwrap_or(IZ)
}

/// Where the tables lie in the scratch, by the degrees.
#[derive(Clone, Copy, Debug)]
struct Layout {
    p: usize,
    q: usize,
    /// The u basis derivatives, `(p + 1)²`.
    nu: usize,
    /// The v basis derivatives, `(q + 1)²`.
    nv: usize,
    /// A2.3's work tables for the larger degree `r`: `ndu` `(r + 1)²`, `left`, `right`
    /// `r + 1` each, `a` `2 (r + 1)`; then a direction's partial sums, `(r + 1)(d + 1)`.
    work: usize,
    /// The homogeneous partials at the middle, `(p + 1)(q + 1)(D + 1)`.
    hm: usize,
    /// Everything, with the Taylor factors (`p + 1` and `q + 1`).
    total: usize,
}

impl Layout {
    /// The bases and their work tables, the scratch [`NurbsSurface::homogeneous`] needs (and
    /// more than the Taylor sums' `work`).
    const fn bases(&self) -> usize {
        self.nu + self.nv + self.work
    }

    fn new(p: usize, q: usize, d: usize) -> Self {
        let r = p.max(q) + 1;
        let (nu, nv) = ((p + 1) * (p + 1), (q + 1) * (q + 1));
        // After the bases, `work` holds a direction's sums: `(max(p, q) + 1)(d + 1)`.
        let work = (r * r + 4 * r).max(r * (d + 1));
        let hm = (p + 1) * (q + 1) * (d + 1);
        Self {
            p,
            q,
            nu,
            nv,
            work,
            hm,
            total: nu + nv + work + hm + p + q + 2,
        }
    }
}

/// A row-major matrix of `cols` columns over a slice, read and written by signed indices:
/// 0 outside, a write outside dropped (the pin's `Mat`).
struct Mat<'a> {
    s: &'a mut [Ivl],
    cols: usize,
}

impl Mat<'_> {
    fn idx(&self, i: isize, j: isize) -> Option<usize> {
        let (i, j) = (usize::try_from(i).ok()?, usize::try_from(j).ok()?);
        (j < self.cols).then_some(i * self.cols + j)
    }

    fn at(&self, i: isize, j: isize) -> Ivl {
        self.idx(i, j)
            .and_then(|k| self.s.get(k))
            .copied()
            .unwrap_or(IZ)
    }

    fn set(&mut self, i: isize, j: isize, x: Ivl) {
        if let Some(y) = self.idx(i, j).and_then(|k| self.s.get_mut(k)) {
            *y = x;
        }
    }
}

/// `knots[i]`, NaN outside.
fn knot(knots: &[f64], i: isize) -> f64 {
    usize::try_from(i)
        .ok()
        .and_then(|i| knots.get(i))
        .copied()
        .unwrap_or(f64::NAN)
}

/// A2.3 in intervals at the point `x` on the span `k`: every derivative to order `n` (at
/// most `p`) of the `p + 1` basis functions there, into `ders` (row `kk` the `kk`-th
/// derivatives, `(p + 1)²`; the rows past `n` are not written), in the pin's order
/// (`station::ders_basis`), so its bits. Row `kk` is the same bits whatever `n >= kk`: step
/// `kk` of the derivative loop reads only what the steps before it wrote, and the scale's
/// product runs over the same leading factors (`n < p` is the pin's A2.3 stopped early, as
/// the textbook's own `n` argument stops it; a point's value, `n = 0`, skips the loop).
/// `work` holds A2.3's tables and may hold anything on entry: every slot is written before
/// it is read, so its contents never reach a result.
///
/// Why: `ndu` row `j` and column `j` (and `left[j]`, `right[j]`) are written in step `j`
/// before any read of them, and step `j` reads only `ndu` entries of steps before it and
/// `left`, `right` at `1..=j`. The derivative loop writes `a[0][0]` first for each `r`, then
/// at step `kk` reads only row `s1` at the entries step `kk - 1` wrote (`0` where `r >= kk -
/// 1`, `j1..=j2` and `kk - 1` where `r <= p - kk + 1`), the textbook's own invariant, and
/// row `s2` only after writing it. `work_contents_never_reach_the_bases` checks every
/// degree to 12 with the tables filled with NaN and with finite junk. The scale `p! / (p - kk)!` is the pin's double while that is exact (below 2^53,
/// every degree the pin allows); past it, the exact integer rounded one ulp outward.
pub(crate) fn ders_basis(
    knots: &[f64],
    k: usize,
    p: usize,
    n: usize,
    x: Ivl,
    ders: &mut [Ivl],
    work: &mut [Ivl],
) {
    let n = n.min(p) as isize;
    let r1 = work.len();
    let w = p + 1;
    let (ndu, rest) = work.split_at_mut((w * w).min(r1));
    let (left, rest) = rest.split_at_mut(w.min(rest.len()));
    let (right, a) = rest.split_at_mut(w.min(rest.len()));
    let a = a.get_mut(..2 * w).unwrap_or_default();
    let mut ndu = Mat { s: ndu, cols: w };
    let mut a = Mat { s: a, cols: w };
    let mut ders = Mat { s: ders, cols: w };
    let (k, p) = (k as isize, p as isize);
    let line = |v: &[Ivl], i: isize| {
        usize::try_from(i)
            .ok()
            .and_then(|i| v.get(i))
            .copied()
            .unwrap_or(IZ)
    };
    let put = |v: &mut [Ivl], i: isize, y: Ivl| {
        if let Some(e) = usize::try_from(i).ok().and_then(|i| v.get_mut(i)) {
            *e = y;
        }
    };
    let of = Ivl::from;
    ndu.set(0, 0, of(1.0));
    for j in 1..=p {
        put(left, j, x - of(knot(knots, k + 1 - j)));
        put(right, j, of(knot(knots, k + j)) - x);
        let mut saved = IZ;
        for r in 0..j {
            ndu.set(
                j,
                r,
                of(knot(knots, k + r + 1)) - of(knot(knots, k + 1 - j + r)),
            );
            let temp = ndu.at(r, j - 1) / ndu.at(j, r);
            ndu.set(r, j, saved + line(right, r + 1) * temp);
            saved = line(left, j - r) * temp;
        }
        ndu.set(j, j, saved);
    }
    for j in 0..=p {
        ders.set(0, j, ndu.at(j, p));
    }
    for r in 0..=p {
        let (mut s1, mut s2) = (0_isize, 1_isize);
        a.set(0, 0, of(1.0));
        for kk in 1..=n {
            let mut dd = IZ;
            let rk = r - kk;
            let pk = p - kk;
            if r >= kk {
                a.set(s2, 0, a.at(s1, 0) / ndu.at(pk + 1, rk));
                dd = a.at(s2, 0) * ndu.at(rk, pk);
            }
            let j1 = if rk >= -1 { 1 } else { -rk };
            let j2 = if r - 1 <= pk { kk - 1 } else { p - r };
            for j in j1..=j2 {
                a.set(
                    s2,
                    j,
                    (a.at(s1, j) - a.at(s1, j - 1)) / ndu.at(pk + 1, rk + j),
                );
                dd = dd + a.at(s2, j) * ndu.at(rk + j, pk);
            }
            if r <= pk {
                a.set(s2, kk, (of(0.0) - a.at(s1, kk - 1)) / ndu.at(pk + 1, r));
                dd = dd + a.at(s2, kk) * ndu.at(r, pk);
            }
            ders.set(kk, r, dd);
            core::mem::swap(&mut s1, &mut s2);
        }
    }
    // p! / (p - kk)!, exact in a u128 (31! < 2^103).
    let mut f = p as u128;
    for kk in 1..=n {
        let scale = if f < 1 << 53 {
            of(f as f64)
        } else {
            let x = f as f64;
            Ivl::outward_ulp(x, x)
        };
        for j in 0..=p {
            ders.set(kk, j, ders.at(kk, j) * scale);
        }
        f *= (p - kk) as u128;
    }
}

mod tight;

#[cfg(test)]
mod tests;
