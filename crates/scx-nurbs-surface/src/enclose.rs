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

use core::hash::{Hash, Hasher};
use std::collections::HashMap;
use std::sync::{Mutex, OnceLock};

use scx_base::hash::FixedState;
use scx_num::eft::less_product;
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_nurbs::{Approach, KnotVector, MAX_ORDER, NurbsError};

use crate::surface::line_on;
use crate::{CopySpan, EnclosureCause, NurbsSurface, NurbsSurfaceError, ParamAxis, Result};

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

/// The half width, in the parameters, of the narrowest box a foot on a surface is proved in
/// (scx-surface `Search::foot_at`): what the sums' rounding is weighed against
/// ([`NurbsSurface::far_out`]).
const FOOT_BOX: f64 = 1e-9;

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
    /// it smoothly, and a mean-value form over it would need it to), of a direction with no
    /// period, or that cannot be placed ([`NurbsSurface::own_parts`]), is as given.
    fn on_own_copy(&self, axis: ParamAxis, t: Ivl) -> Ivl {
        let one = self.period(axis).filter(|&p| t.hi - t.lo < p);
        match self.own_parts(axis, t).as_deref() {
            Some(&[own]) if one.is_some() => own,
            _ => t,
        }
    }

    /// The ranges of the net's own knots whose points are, copy for copy, the points of `t`
    /// along `axis`: a range within the knots as it is; along a direction with a period, one on
    /// another copy moved onto them, one across the cut as its parts on both sides, and one a
    /// period or more wide as the whole of them, each rounded outward.
    ///
    /// `None` for a range that cannot be placed so: one not finite, one that leaves the knots of
    /// a direction with no period, or of one whose period does not end on the last knot
    /// ([`NurbsSurface::period_meets_knots`]), and one too many periods out for its copy to be
    /// told ([`NurbsSurface::copies_met`]).
    #[must_use]
    pub fn own_parts(&self, axis: ParamAxis, t: Ivl) -> Option<Vec<Ivl>> {
        let (a, b) = self.knot_vector(axis).ends();
        if a <= t.lo && t.hi <= b {
            return Some(vec![t]);
        }
        if !t.is_finite() || self.period(axis).is_none() || !self.period_meets_knots(axis) {
            return None;
        }
        self.copies_met(axis, t.lo, t.lo)?;
        let parts = self.param_domain(axis).wrapped(t.lo, t.hi)?;
        Some(parts.into_iter().map(|(lo, hi)| Ivl::new(lo, hi)).collect())
    }

    /// Whether `[lo, hi]` along `axis` is read as it is: within the net's own knots, along a
    /// direction with no period, or an end no number.
    #[inline]
    #[must_use]
    pub fn read_in_place(&self, axis: ParamAxis, lo: f64, hi: f64) -> bool {
        let (a, b) = self.knot_vector(axis).ends();
        (a <= lo && hi <= b) || self.period(axis).is_none() || !(lo.is_finite() && hi.is_finite())
    }

    /// The ranges of the net's own knots that hold every place [`NurbsSurface::home`] reads the
    /// surface at for a parameter in `t`: for a bound of its values over `t`, or a search of it
    /// there, from either side: a place on the cut, one that only rounds onto it too, is held at both
    /// of the knots' ends, the one that `t` does not come to as a part of no width.
    /// [`NurbsSurface::own_parts`]' where it has them, each taken out to what `home` reads, a
    /// rounding off the exact copy. Where the period does not meet the last knot
    /// ([`NurbsSurface::period_meets_knots`]) the part of `t` on the knots as it is, and what lies
    /// past them moved by the period, as a parameter there is read. That a place on one copy is a
    /// place on another is not shown by them there; a proof that needs it takes `own_parts`, which
    /// has none.
    ///
    /// `None` for a range not finite, one that leaves the knots of a direction with no period, one
    /// too many periods out for its copy to be told ([`NurbsSurface::copies_met`]), and one so far
    /// from the knots that the difference overflows.
    #[must_use]
    pub fn parts_read(&self, axis: ParamAxis, t: Ivl) -> Option<Vec<Ivl>> {
        let own = self.own_parts(axis, t);
        let (a, b) = self.knot_vector(axis).ends();
        let Some(p) = self.period(axis).filter(|_| !(a <= t.lo && t.hi <= b)) else {
            return own;
        };
        if !t.is_finite() {
            return None;
        }
        let mut out = match own {
            Some(own) => own,
            None => self.parts_past_knots(axis, t)?,
        };
        if t.hi - t.lo >= p {
            return Some(vec![Ivl::new(a, b)]);
        }
        // `home` keeps the order on one copy, so what it reads lies between the ends' own places,
        // over the cut where the way between is a period short.
        let ([below, from], [to, above]) = (self.homes(axis, t.lo), self.homes(axis, t.hi));
        if from.is_nan() || to.is_nan() {
            return None;
        }
        let further = (to - from) - (t.hi - t.lo);
        if further < -0.5 * p {
            // What the range leaves out lies between the two: a part belongs to the end it is
            // nearer to than half of that, however long the range is.
            let reach = (0.5 * (from - to)).max(0.0);
            take_out(&mut out, Ivl::new(from, b), reach);
            take_out(&mut out, Ivl::new(a, to), reach);
            return Some(out);
        }
        // Else nothing but the cut, read at both ends, where the way is a period too long.
        if further <= 0.5 * p {
            take_out(&mut out, Ivl::new(from, to), 0.5 * p);
        }
        // Only an end of the range can be read on the cut now, and it is at the knots' other end from
        // its other side: a part of its own, for what lies between is not read, short as it may be
        // where the period ends before the last knot.
        for end in [below, above] {
            take_out(&mut out, Ivl::from(end), 0.0);
        }
        Some(out)
    }

    /// The part of `t` on the knots of `axis` as it is, and what lies past them moved by whole
    /// periods, for a period that does not meet the last knot
    /// ([`NurbsSurface::period_meets_knots`]). `None` where the copy of `t` cannot be told.
    fn parts_past_knots(&self, axis: ParamAxis, t: Ivl) -> Option<Vec<Ivl>> {
        self.copies_met(axis, t.lo, t.lo)?;
        let (a, b) = self.knot_vector(axis).ends();
        let domain = self.param_domain(axis);
        let mut out = Vec::new();
        if t.lo <= b && a <= t.hi {
            out.push(Ivl::new(t.lo.max(a), t.hi.min(b)));
        }
        for (lo, hi, past) in [(t.lo, t.hi.min(a), t.lo < a), (t.lo.max(b), t.hi, b < t.hi)] {
            if past {
                let moved = domain.wrapped(lo, hi).unwrap_or_else(|| vec![(lo, hi)]);
                out.extend(
                    (moved.into_iter()).map(|(lo, hi)| Ivl::new(lo.clamp(a, b), hi.clamp(a, b))),
                );
            }
        }
        Some(out)
    }

    /// The lines the piece `on` ([`NurbsSurface::row_span`], by this net's own knots) lies
    /// between along `axis`, on the copy it is on: where [`NurbsSurface::knot_lines`] writes
    /// them. `None` for a span that is not one.
    #[must_use]
    pub fn row_lines(&self, axis: ParamAxis, on: CopySpan) -> Option<[f64; 2]> {
        let knots = self.knot_vector(axis).knots();
        let (lo, hi) = (*knots.get(on.span)?, *knots.get(on.span + 1)?);
        let Some(p) = self.period(axis).filter(|_| on.turns != 0.0) else {
            return Some([lo, hi]);
        };
        let (a, b) = self.knot_vector(axis).ends();
        // a copy's start is the end of the one below
        let start = if lo == a {
            line_on([a, b], p, b, on.turns - 1.0)
        } else {
            line_on([a, b], p, lo, on.turns)
        };
        Some([start, line_on([a, b], p, hi, on.turns)])
    }

    /// `t` along `axis`, a range of the copy the piece `on` is on, in the parameters the piece's
    /// formula takes: moved back by whole periods, rounded outward, and an end written on one of
    /// the piece's lines taken out to the knot itself, so that the boxes of a range cut at its
    /// lines hold all of it between them.
    #[must_use]
    pub fn on_row(&self, axis: ParamAxis, on: CopySpan, t: Ivl) -> Option<Ivl> {
        if on.turns == 0.0 {
            return Some(t);
        }
        let [lo, hi] = self.row_lines(axis, on)?;
        let knots = self.knot_vector(axis).knots();
        let (a, b) = (*knots.get(on.span)?, *knots.get(on.span + 1)?);
        let own = self.param_domain(axis).turned_back(t, on.turns);
        Some(Ivl::new(
            if t.lo == lo { own.lo.min(a) } else { own.lo },
            if t.hi == hi { own.hi.max(b) } else { own.hi },
        ))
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
    /// only for a range that cannot be placed on the domain ([`NurbsSurface::own_parts`]).
    pub fn partials_over_copies<const N: usize>(
        &self,
        uv: [Ivl; 2],
        about: About<D>,
    ) -> Result<SurfaceJet<[Ivl; D], N>> {
        check_order::<N>()?;
        let parts = |axis: ParamAxis, t: Ivl| -> Result<Vec<(Ivl, usize)>> {
            let knots = self.knot_vector(axis);
            let mut out = Vec::new();
            for r in self.own_parts(axis, t).unwrap_or_else(|| vec![t]) {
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
    /// The pieces are carried on along a direction with a period too, where the surface past an
    /// end is not the piece but the net on another copy: this is for a caller that wants the
    /// piece, or whose box is on the net's own knots. What the surface is over a box anywhere
    /// is [`NurbsSurface::partials_over_lifted`].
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

    /// The partials, to order `N`, of the surface over a box anywhere, as a parameter there is
    /// read: along a direction with a period, on the net's own knots, on both sides of the cut
    /// where the box passes it ([`NurbsSurface::own_parts`]); past an end of one without, on the
    /// end pieces continued ([`NurbsSurface::partials_over_continued`]). Row `PF9189`: the piece
    /// carried on past a cut is not the surface there.
    ///
    /// Values only, as [`NurbsSurface::partials_over_copies`]: the surface on the cut's two sides
    /// is one to within [`NurbsSurface::cut_gap`], with no continuity of the partials, so a
    /// mean-value form over a box that passes a cut counts that gap.
    ///
    /// # Errors
    ///
    /// As [`NurbsSurface::partials_over`] with continuity 0, [`EnclosureCause::BoxOutside`] only
    /// for a range that leaves the knots of a direction with a period and cannot be placed on
    /// them.
    pub fn partials_over_lifted<const N: usize>(
        &self,
        uv: [Ivl; 2],
        about: About<D>,
    ) -> Result<SurfaceJet<[Ivl; D], N>> {
        let on_knots = |axis: ParamAxis, t: Ivl| {
            let (a, b) = self.knot_vector(axis).ends();
            self.period(axis).is_none() || a <= t.lo && t.hi <= b
        };
        let [u, v] = uv;
        if on_knots(ParamAxis::U, u) && on_knots(ParamAxis::V, v) {
            return self.partials_over_continued::<N>(uv, 0, about);
        }
        let own = |axis: ParamAxis, t: Ivl| -> Result<Vec<Ivl>> {
            check_range(axis, t)?;
            if self.period(axis).is_none() {
                return Ok(vec![t]);
            }
            self.own_parts(axis, t).ok_or_else(|| {
                let d = self.knot_vector(axis).domain();
                NurbsSurfaceError::Enclosure(EnclosureCause::BoxOutside {
                    axis,
                    range: [t.lo, t.hi],
                    domain: [d.min(), d.max()],
                })
            })
        };
        let (us, vs) = (own(ParamAxis::U, u)?, own(ParamAxis::V, v)?);
        let mut out: Option<SurfaceJet<[Ivl; D], N>> = None;
        for &u in &us {
            for &v in &vs {
                let p = self.partials_over_continued::<N>([u, v], 0, about)?;
                out = Some(match out {
                    None => p,
                    Some(h) => hull(&h, &p),
                });
            }
        }
        // Each direction has at least one part.
        out.ok_or(NurbsSurfaceError::Defect {
            why: "partials_over_lifted: a box with no part",
        })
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
        let screen = match middles.enclosure::<N>(&key) {
            Kept::Jet(jet) => return Ok(jet),
            Kept::Unproved(weight) => return Err(unproved(weight)),
            Kept::Not { screen } => screen,
        };
        let (p, q) = (
            self.knot_vector(ParamAxis::U).degree(),
            self.knot_vector(ParamAxis::V).degree(),
        );
        let lay = Layout::new(p, q, D);
        let jet = scratch(lay.total, |buf| {
            self.piece_in::<N>(span, uv, about, lay, buf, screen)
        });
        middles.keep_answer(key, &jet);
        jet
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
        self.expansion_by::<N>(span, uv, about, false)
    }

    /// [`NurbsSurface::expansion`] for a caller that reads it over `uv` first and has no use for
    /// it where the weight is not proved positive there. Where that is found before the net's
    /// points are summed, it is the error at once that [`Expansion::partials_over`] would give
    /// over `uv`; else the expansion, whose weight over `uv` is still to be proved.
    ///
    /// Errors as [`NurbsSurface::expansion`], and with
    /// [`EnclosureCause::WeightsNotPositive`].
    pub fn expansion_over<const N: usize>(
        &self,
        span: [usize; 2],
        uv: [Ivl; 2],
        about: About<D>,
    ) -> Result<Expansion<'_, D, N>> {
        self.expansion_by::<N>(span, uv, about, true)
    }

    /// [`NurbsSurface::expansion`], or with `over` [`NurbsSurface::expansion_over`].
    fn expansion_by<const N: usize>(
        &self,
        span: [usize; 2],
        uv: [Ivl; 2],
        about: About<D>,
        over: bool,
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
        let screen = over
            && match (self.middles()).unproved::<N>(&BoxKey::new::<N>(span, at, flat, uv, about)) {
                Kept::Unproved(weight) => return Err(unproved(weight)),
                Kept::Not { screen } => screen,
                Kept::Jet(_) => false,
            };
        let mut hm = Table::zeros(lay.hm);
        let made = scratch(lay.bases(), |bases| {
            self.homogeneous::<N>(
                span,
                at,
                flat,
                about,
                lay,
                bases,
                hm.slice_mut(lay.hm),
                true,
                screen.then_some(uv),
            )
        });
        let (o, add_back) = match made {
            Ok(made) => made,
            Err(e) => {
                let key = BoxKey::new::<N>(span, at, flat, uv, about);
                self.middles().keep_answer::<N>(key, &Err(e));
                return Err(e);
            }
        };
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
    /// Past a span. The basis functions of a direction's span sum to 1 as polynomials (their
    /// derivatives to 0), so about any net entry `P_e` the sum is `P_e + Σ_i N_i (P_i - P_e)`:
    /// the same value in the reals at every `m`, in the span or past it. The two forms round
    /// differently. Past an end the functions grow, `k` span lengths out like `k^p` with
    /// alternating signs (at `k = 1` a clamped Bezier span's first is `2^p` already), and the
    /// plain sum's terms `N_i P_i` cancel down from that size times the net's distance from the
    /// origin; about the entry at that end the terms are the size of the net's steps there (row
    /// `PF6275`: a round's net whose first span is 2e-6 long, read 0.0055 past it, had a point's
    /// box 0.04 wide). Each term's own subtraction rounds too, so nearer in the second form is
    /// no better, and can be wider. Which is taken is a choice of conditioning alone: the second
    /// where `m` lies more than one span length past an end of the direction's span, the plain
    /// sum elsewhere. It reads `m` and the knots alone, as the memo's key does.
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
        screen: bool,
    ) -> Result<SurfaceJet<[Ivl; D], N>> {
        let (bases, rest) = buf.split_at_mut(lay.bases());
        let (hm, pows) = rest.split_at_mut(lay.hm);
        let at = uv.map(Ivl::mid);
        let flat = point_at(uv, at);
        // For a range of values about the middle, an identical box reads the result
        // in `piece`. Use any table already there, but spare the copy of a whole
        // table for this one point enclosure (100 intervals for a rational biquartic
        // in three dimensions, against the three the box keeps).
        // perf: it trades time for memory (PF10188). A box of another width or a derivative
        // about the same middle sums the table again: up to 3.5 % more instructions on a
        // whole blend of nets, whose peak memory falls from 7.4 to 4.3 GiB; eight widths
        // about one middle, this call alone, take 3.0 to 4.3 times as many. Keeping a table
        // from the second time its middle is asked for is row PF10418.
        // Where weights are not proved positive the same halves are asked again with their
        // partials, and only the boxes that are proved come this far.
        let keep = N != 0 || !matches!(about, About::Middle) || screen;
        let screen = screen.then_some(uv);
        let (o, add_back) =
            self.homogeneous::<N>(span, at, flat, about, lay, bases, hm, keep, screen)?;
        self.taylor::<N>(lay, hm, at, flat, uv, (o, add_back), bases, pows)
    }

    /// `H^(a,b)(m)` at `at` into `hm` (`lay.hm` long, zero), before any point is subtracted
    /// ([`NurbsSurface::homogeneous`]); `bases` (`lay.bases()` long, zero) is scratch. A
    /// polynomial surface sums its weight at `(0, 0)` only for `middle`. With `near`, a point by
    /// the piece, it is `H` less `near w`, each net entry taken from there before it is summed
    /// ([`NurbsSurface::near`]).
    ///
    /// `lanes` is what is summed of them. No lane reads another, so the weight's sums and the
    /// points' apart are the bits of both at once; `bases` holds the bases from the one to the
    /// other.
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
        near: Option<[f64; D]>,
        lay: Layout,
        bases: &mut [Ivl],
        hm: &mut [Ivl],
        lanes: Lanes,
    ) {
        let (p, q) = (lay.p, lay.q);
        let (nu, rest) = bases.split_at_mut(lay.nu);
        let (nv, work) = rest.split_at_mut(lay.nv);
        // The orders of `H` the Taylor sum reads: every one across a box, `N` along a point.
        let ou = if flat_u { p.min(N) } else { p };
        let ov = if flat_v { q.min(N) } else { q };

        // The bases to those orders only: the rows past them are never read. `work` is not
        // cleared between the two: `ders_basis` writes every slot it reads.
        if lanes != Lanes::Points {
            ders_basis(self.knots(ParamAxis::U), ku, p, ou, Ivl::from(um), nu, work);
            ders_basis(self.knots(ParamAxis::V), kv, q, ov, Ivl::from(vm), nv, work);
        }
        // How many of a point's coordinates are summed.
        let coords = if lanes == Lanes::Weight { 0 } else { D };

        // H^(a,b)(m), a <= ou, b <= ov, each coordinate then the weight: `hm[(a (q + 1) + b)
        // (D + 1) + e]`, summed one direction at a time (`work` is free after the bases).
        let st = D + 1;
        let rational = self.weighted_points().zip(self.weights());
        let want_w = |a: usize, b: usize| {
            lanes != Lanes::Points && (rational.is_some() || (middle && a == 0 && b == 0))
        };
        let net = |i: usize, j: usize| {
            let (row, col) = (ku + i - p, kv + j - q);
            let (point, w) = match rational {
                Some((wp, wn)) => (wp.get(row, col), wn.get(row, col).copied()),
                None => (self.points().get(row, col), Some(1.0)),
            };
            let (point, w) = (
                point.copied().unwrap_or([f64::NAN; D]),
                w.unwrap_or(f64::NAN),
            );
            let mut from = point.map(Ivl::from);
            if let Some(c) = near {
                for ((x, h), c) in from.iter_mut().zip(point).zip(c) {
                    let (to, off) = less_product(h, c, w);
                    *x = Ivl::from(to) + Ivl::new(-off, off);
                }
            }
            (from, w)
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
        // past a span's end each direction's sum is taken about its net entry at that end
        // (`piece_in`, "Past a span")
        let bu = past(self.knots(ParamAxis::U), ku, um).map(|end| if end { p } else { 0 });
        let bv = past(self.knots(ParamAxis::V), kv, vm).map(|end| if end { q } else { 0 });
        let (base_f, base_s) = if u_first { (bu, bv) } else { (bv, bu) };
        let mut kept: Vec<Ivl> = Vec::new();
        let t = work.get_mut(..(first.orders + 1) * st).unwrap_or_default();
        for s in 0..=second.deg {
            // the second direction's base row first
            let s = if base_s.is_some_and(|b| b > 0) {
                second.deg - s
            } else {
                s
            };
            // t[fa] = Σ_f N_fa,f P(f, s), each lane: exact net entries, point products. Each
            // net entry is read once for every order `fa`; each `t[fa]` still takes its terms
            // in the order of `f`, so the sums are the same bits.
            t.fill(IZ);
            if let Some(f0) = base_f {
                let entry = |f: usize| {
                    let (i, j) = uv_of(f, s);
                    net(i, j)
                };
                let (x0, w0) = entry(f0);
                for f in (0..=first.deg).filter(|&f| f != f0) {
                    let (x, w) = entry(f);
                    for (fa, ta) in t.chunks_exact_mut(st).enumerate() {
                        let n = get(first.n, fa * (first.deg + 1) + f);
                        let (tx, tw) = ta.split_at_mut(D);
                        for ((te, &x), &x0) in tx.iter_mut().zip(&x).zip(&x0).take(coords) {
                            *te = *te + n * (x - x0);
                        }
                        if let Some(te) = tw.first_mut() {
                            *te = *te + n * (Ivl::from(w) - Ivl::from(w0));
                        }
                    }
                }
                for (te, x) in t.iter_mut().zip(x0.into_iter().chain([Ivl::from(w0)])) {
                    *te = *te + x;
                }
            }
            for f in (0..=first.deg).filter(|_| base_f.is_none()) {
                let (i, j) = uv_of(f, s);
                let (point, w) = net(i, j);
                for fa in 0..=first.orders {
                    let ta = t.get_mut(fa * st..(fa + 1) * st).unwrap_or_default();
                    let w_too = want_w(fa, 0) || want_w(0, fa);
                    let n = get(first.n, fa * (first.deg + 1) + f);
                    let (tx, tw) = ta.split_at_mut(D);
                    if coords == D
                        && let Some(tx) = tx.first_chunk_mut::<D>()
                    {
                        // (an entry less a point by the piece is no number but an interval)
                        if near.is_none() {
                            Ivl::add_times_points(tx, n, &point.map(|x| x.lo));
                        } else {
                            Ivl::add_products(tx, n, &point);
                        }
                    }
                    if w_too && let Some(te) = tw.first_mut() {
                        *te = *te + n.times_point(w);
                    }
                }
            }
            let base = base_s == Some(s);
            if base {
                kept = t.to_vec();
            } else {
                for (te, &k) in t.iter_mut().zip(&kept) {
                    *te = *te - k;
                }
            }
            // H(fa, sb) += N_sb,s t[fa]; the base row's factor is 1 at order 0, 0 past it.
            for sb in 0..=if base { 0 } else { second.orders } {
                let n = if base {
                    Ivl::from(1.0)
                } else {
                    get(second.n, sb * (second.deg + 1) + s)
                };
                for fa in 0..=first.orders {
                    let (a, b) = uv_of(fa, sb);
                    let at = (a * (q + 1) + b) * st;
                    let (Some(h), Some(ta)) =
                        (hm.get_mut(at..at + st), t.get(fa * st..(fa + 1) * st))
                    else {
                        continue;
                    };
                    let (hx, hw) = h.split_at_mut(D);
                    if coords == D
                        && let (Some(hx), Some(x)) =
                            (hx.first_chunk_mut::<D>(), ta.first_chunk::<D>())
                    {
                        Ivl::add_products(hx, n, x);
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

    /// Whether the surface lies so far from the origin for its own size that `S - o` is enclosed
    /// from its net less a point of its own ([`NurbsSurface::partials_over`] and its kin about
    /// [`About::Point`]), and not from its net as stored (row `PF8543`).
    ///
    /// The plain sums round at the size of the coordinates, whatever `o`: `2^-52` of the largest
    /// for each of their operations ([`NurbsSurface::roundings`]). A foot is proved in a box
    /// [`FOOT_BOX`] each way, that parameter times the surface's speed in space, and that rounding
    /// is in it twice: in Newton's foot, its middle, and in the image that must fall inside. Where
    /// the two reach the box, no proof there closes but by luck. The speed is the net's extent
    /// along the direction over the domain's width, the slower direction's. Nearer than that every
    /// enclosure is the plain one, bit for bit.
    #[must_use]
    pub fn far_out(&self) -> bool {
        *self.middles().far.get_or_init(|| {
            let net = self.points();
            let most = |m: f64, x: f64| m.max(x.abs());
            let size = net.points().iter().flatten().copied().fold(0.0, most);
            // along a direction, the farthest a point stands from the first of its row or column
            let speed = |axis| {
                let (knots, along_u) = (self.knot_vector(axis), axis == ParamAxis::U);
                let mut extent = 0.0;
                for (i, row) in net.rows().enumerate() {
                    for (j, x) in row.iter().enumerate() {
                        let first = if along_u {
                            net.get(0, j)
                        } else {
                            net.get(i, 0)
                        };
                        for (x, f) in x.iter().zip(first.unwrap_or(x)) {
                            extent = most(extent, x - f);
                        }
                    }
                }
                extent / knots.domain().length()
            };
            let slower = speed(ParamAxis::U).min(speed(ParamAxis::V));
            let rounding = size * f64::EPSILON * self.roundings();
            slower > 0.0 && rounding.is_finite() && 2.0 * rounding >= FOOT_BOX * slower
        })
    }

    /// How many operations round at the size of the coordinates between the net as stored and
    /// `S - o` about a point `o` by the surface, each of which widens an interval by an ulp each
    /// way (and by up to half of one more, as its ends round to nearest first).
    ///
    /// One sum over the net takes `7 (p + q) + 4`. For each degree the basis functions take six:
    /// a knot's difference and the denominator's, a reciprocal and a product for the quotient, a
    /// product by the difference, and an addition. The two sums take a product each and
    /// `p + 1` and `q + 1` additions. A polynomial net has that one sum. A rational net has two,
    /// `w P` and `w`, the second taken `o` times, which is one operation more. The curve's own
    /// point is the last.
    fn roundings(&self) -> f64 {
        let sum = 7 * (self.degree(ParamAxis::U) + self.degree(ParamAxis::V)) + 4;
        let all = if self.is_rational() {
            2 * sum + 2
        } else {
            sum + 1
        };
        all as f64
    }

    /// The piece's first control point, which its sums are taken about where the surface is
    /// [`NurbsSurface::far_out`]; `None` elsewhere. [`less_product`] holds each stored entry less
    /// `c w` to an ulp of the difference, and the sums of those round at the size of the piece.
    /// The surface is the stored one either way.
    fn near(&self, [ku, kv]: [usize; 2], lay: Layout) -> Option<[f64; D]> {
        if !self.far_out() {
            return None;
        }
        self.points()
            .get(ku.checked_sub(lay.p)?, kv.checked_sub(lay.q)?)
            .copied()
    }

    /// `H^(a,b)(m)` at `at` into `hm` (`lay.hm` long, zero), less `o w` where `about` names
    /// a point `o`; `bases` (`lay.bases()` long, zero) is scratch. The orders summed are every
    /// one in a direction across a box, `N` in one `flat` (one point wide at `at`). The point
    /// subtracted, and whether it is added back.
    ///
    /// The sums before the point is subtracted ([`NurbsSurface::sums`]) are read from the
    /// surface's [`Middles`] if present. On a miss, `keep` decides whether to save the
    /// table. The sums read the net, the spans, the middle's bits, the orders, the
    /// direction summed first and whether
    /// a polynomial's weight is summed, all in the key, so a table kept is the one summed
    /// afresh, bit for bit.
    ///
    /// With `screen`, a box, the weight is summed first where nothing is kept, and where it is
    /// not proved positive over the box the sums end there, with the error
    /// [`NurbsSurface::taylor`] gives over that box. It is the only error.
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
        keep: bool,
        screen: Option<[Ivl; 2]>,
    ) -> Result<(Option<[f64; D]>, bool)> {
        let (p, q) = (lay.p, lay.q);
        let [flat_u, flat_v] = flat;
        // The orders of `H` the Taylor sum reads: every one across a box, `N` along a point.
        let ou = if flat_u { p.min(N) } else { p };
        let ov = if flat_v { q.min(N) } else { q };
        let st = D + 1;
        let rational = self.weighted_points().zip(self.weights());
        // A polynomial surface's weight sum is needed only for the middle's point.
        let middle = matches!(about, About::Middle);
        let near = match about {
            About::Point(_) => self.near(span, lay),
            About::Origin | About::Middle => None,
        };
        let key = MiddleKey {
            near: near.is_some(),
            span,
            at: at.map(f64::to_bits),
            orders: [ou, ov],
            flat,
            weight: rational.is_none() && middle,
        };
        let middles = self.middles();
        if !middles.read(&key, hm) {
            let mut sum = |hm: &mut [Ivl], lanes| {
                self.sums::<N>(span, at, flat, middle, near, lay, bases, hm, lanes);
            };
            if let Some(uv) = screen.filter(|_| rational.is_some()) {
                sum(hm, Lanes::Weight);
                let weight = weight_over(lay, hm, at, [ou, ov], uv);
                if !is_proved(weight) {
                    return Err(unproved(weight));
                }
                sum(hm, Lanes::Points);
            } else {
                sum(hm, Lanes::All);
            }
            if keep {
                middles.keep(key, hm);
            }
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
            // what is still to subtract: `o`, or `o` from the point the sums were taken about
            let o: [Ivl; D] = match near {
                Some(c) => core::array::from_fn(|e| match (o.get(e), c.get(e)) {
                    (Some(&o), Some(&c)) => Ivl::from(o) - Ivl::from(c),
                    _ => IZ,
                }),
                None => o.map(Ivl::from),
            };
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
                            *he = *he - oe * w;
                        }
                    }
                }
            } else {
                // A polynomial's weight is 1: S - o moves only the point.
                for (he, &oe) in hm.iter_mut().zip(&o) {
                    *he = *he - oe;
                }
            }
        }

        Ok((o, add_back))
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
        let r = work.get_mut(..(ou + 1) * st).unwrap_or_default();
        for b in 0..=N.min(ov) {
            for i in 0..=ou {
                let row = (i * (q + 1)) * st;
                let (mut x, mut w) = lanes_at::<D>(hm, row + b * st);
                if !point_v {
                    for j in b + 1..=q {
                        let (term, wj) = lanes_at::<D>(hm, row + j * st);
                        let by = get(pv, j - b);
                        Ivl::add_products(&mut x, by, &term);
                        if rational {
                            w = w + wj * by;
                        }
                    }
                }
                if let Some((to, tw)) =
                    (r.get_mut(i * st..)).and_then(<[Ivl]>::split_first_chunk_mut)
                {
                    *to = x;
                    if let Some(tw) = tw.first_mut() {
                        *tw = w;
                    }
                }
            }
            for a in 0..=(N - b).min(ou) {
                let (mut h, mut hw) = lanes_at::<D>(r, a * st);
                if !point_u {
                    for i in a + 1..=p {
                        let (term, wi) = lanes_at::<D>(r, i * st);
                        let by = get(pu, i - a);
                        Ivl::add_products(&mut h, by, &term);
                        if rational {
                            hw = hw + wi * by;
                        }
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
        self.check_box(uv)?;
        let key = BoxKey::new::<N>(self.span, self.at, self.flat, uv, self.about);
        let middles = self.surface.middles();
        match middles.enclosure::<N>(&key) {
            Kept::Jet(jet) => return Ok(jet),
            Kept::Unproved(weight) => return Err(unproved(weight)),
            Kept::Not { .. } => {}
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
        });
        middles.keep_answer(key, &jet);
        jet
    }

    /// Whether the expansion serves the box `uv`: its ranges finite and in order, and the
    /// point `m` in a direction the expansion is one point wide in.
    fn check_box(&self, uv: [Ivl; 2]) -> Result<()> {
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
        Ok(())
    }

    /// The first partial of the piece along `across` over the box `uv`, enclosed with the
    /// surface's travel along the other direction taken out before the quotient; `None`
    /// where that takes nothing out (a polynomial surface, whose partial has no quotient, and
    /// an expansion one point wide along the other direction or not taken about the middle),
    /// and at `N = 0`, whose expansion does not hold the first partial across a point.
    /// One point wide along `across` alone (a round's rim) the travel is there all the same.
    ///
    /// With `x` the other direction and `y` this one, both from the expansion's point, the
    /// quotient rule reads `S_y = (A_y - w_y S) / w`, and `A_y` and `w_y S` both hold the
    /// surface's travel along `x`: it cancels in the reals and not in intervals, so on a long
    /// narrow piece (a small round's, span by span along its edge) the partial across comes
    /// out as wide as the piece is long times `w_y / w`, whatever the round's size (row
    /// `PF10743`: 0.25 wide where the partial's values are 0.0077 apart). For any constant
    /// `t`, `S - t x` has the same partial along `y`, and it is `(A - t x w) / w`. So the
    /// quotient is taken of `B = A - t x w`, a polynomial whose partials at the point are
    /// `H^(i,j) - i t w^(i-1,j)`, `i` to one past the degree, each formed in intervals.
    ///
    /// `t` is an estimate of the partial along `x` at the point: `H / w` there, each read at
    /// the middle of its interval. No bound on it is needed: the result holds the partial for
    /// every `t`, and a poor one leaves more of the travel in and only widens it.
    ///
    /// Neither this nor [`Expansion::partials_over`]'s entry lies inside the other in general
    /// (a wide box over weights that vary along `x`), so a caller meets the two.
    ///
    /// Errors as [`Expansion::partials_over`].
    pub fn partial_less_travel(&self, across: ParamAxis, uv: [Ivl; 2]) -> Result<Option<[Ivl; D]>> {
        self.check_box(uv)?;
        let [flat_u, flat_v] = self.flat;
        let still = if across == ParamAxis::U {
            flat_v
        } else {
            flat_u
        };
        if N == 0 || !self.surface.is_rational() || !self.add_back || still {
            return Ok(None);
        }
        // `S - o` is 0 at the point, so its partial there is `H / w` alone.
        let (a, b) = if across == ParamAxis::U {
            (0, 1)
        } else {
            (1, 0)
        };
        let (Some((_, w)), Some((h, _))) = (self.homogeneous(0, 0), self.homogeneous(a, b)) else {
            return Ok(None);
        };
        let t = h.map(|h| h.mid() / w.mid());
        if !t.iter().all(|x| x.is_finite()) {
            return Ok(None);
        }
        self.less_travel(across, uv, t).map(Some)
    }

    /// [`Expansion::partial_less_travel`] for the travel `t` a unit of the other parameter:
    /// the partial is held whatever `t` is.
    fn less_travel(&self, across: ParamAxis, uv: [Ivl; 2], t: [f64; D]) -> Result<[Ivl; D]> {
        let along_v = across == ParamAxis::U;
        // The homogeneous partial of order `i` along `x` and `j` along `y`. One not held (past
        // the degree, or past `N` where the box is the point `m` along `y`) has no term: the
        // partial, or the power of `y` it is multiplied by, is exactly 0.
        let h = |i: usize, j: usize| {
            let (a, b) = if along_v { (j, i) } else { (i, j) };
            self.homogeneous(a, b).unwrap_or(([IZ; D], IZ))
        };
        let ([u, v], [um, vm]) = (uv, self.at);
        let (du, dv) = (u - Ivl::from(um), v - Ivl::from(vm));
        let (dx, dy, p, q) = if along_v {
            (dv, du, self.lay.q, self.lay.p)
        } else {
            (du, dv, self.lay.p, self.lay.q)
        };
        let one = Ivl::from(1.0);
        // `B`, `B_y`, `w` and `w_y` over the box: the Taylor sums in `y`, then in `x`. The
        // travel comes off each partial at the point, before any range of `y` is in it: off the
        // sums it would not cancel.
        // perf: `dy^j / j!` is worked out once, not for every order of `x`.
        let (b, by, w, wy) = scratch(q + 1, |fys| {
            powers(fys, dy);
            let (mut b, mut by) = ([IZ; D], [IZ; D]);
            let (mut w, mut wy) = (IZ, IZ);
            let mut fx = one;
            for i in 0..=p + 1 {
                let n = Ivl::from(i as f64);
                if i > 0 {
                    fx = fx * dx * (one / n);
                }
                let (mut r, mut ry) = ([IZ; D], [IZ; D]);
                let (mut rw, mut rwy) = (IZ, IZ);
                for j in 0..=q {
                    let (mut a, wj) = h(i, j);
                    if i > 0 {
                        let less = n * h(i - 1, j).1;
                        for (a, &t) in a.iter_mut().zip(&t) {
                            *a = *a - Ivl::from(t) * less;
                        }
                    }
                    if j > 0 {
                        let fy = get(fys, j - 1);
                        for (r, &a) in ry.iter_mut().zip(&a) {
                            *r = *r + a * fy;
                        }
                        rwy = rwy + wj * fy;
                    }
                    let fy = get(fys, j);
                    for (r, &a) in r.iter_mut().zip(&a) {
                        *r = *r + a * fy;
                    }
                    rw = rw + wj * fy;
                }
                for (out, row) in [(&mut b, r), (&mut by, ry)] {
                    for (o, x) in out.iter_mut().zip(row) {
                        *o = *o + x * fx;
                    }
                }
                w = w + rw * fx;
                wy = wy + rwy * fx;
            }
            (b, by, w, wy)
        });
        // NaN is not proved positive either.
        if w.lo.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return Err(NurbsSurfaceError::Enclosure(
                EnclosureCause::WeightsNotPositive { weight: w },
            ));
        }
        let recip = Ivl::checked(1.0 / w.hi, 1.0 / w.lo);
        Ok(core::array::from_fn(|e| {
            (get(&by, e) - wy * (get(&b, e) * recip)) * recip
        }))
    }
}

/// The homogeneous partials `H^(a,b)` at the middles of the boxes a surface's enclosures
/// took, before any point is subtracted, by piece and middle: the pin's `MiddleMemo`
/// (`geom::nurbs_enclosure`, `partials_over_piece_memo`), held by the surface
/// ([`NurbsSurface::middles`]) rather than by a thread. A solve encloses one box at its
/// middle and over itself, and again in later passes (a rim's trace, a survey's edges, a
/// march's certificate), all about one middle; the sums are the larger part of an
/// enclosure's work. An order-zero [`About::Middle`] box on its own reads a table
/// but leaves a new one for an expansion or a higher order to keep. A later box with
/// the same middle can then have to sum again.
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
/// Past [`BOXES_CAP`] enclosures that half of the memo is emptied and starts again (the pin's
/// policy). The tables are evicted by use instead (row PF3429): past [`MIDDLES_CAP`] the
/// tables kept become the previous generation, and a table read from it is kept again in the
/// new one, so a table asked within the last two generations survives where the pin's
/// emptying dropped every one (a dense net's survey asks more middles than the cap between
/// two asks of one). Nothing iterates the maps, so their order reaches no result (and their
/// hash is the fixed one, `FixedState`).
/// The maps sit behind an uncontended lock so the surface stays `Sync`; a held lock sums
/// afresh and keeps nothing.
#[derive(Debug, Default)]
pub(crate) struct Middles<const D: usize> {
    held: Mutex<Held<D>>,
    /// [`NurbsSurface::far_out`]'s answer, taken at its first ask.
    far: OnceLock<bool>,
}

/// The tables a [`Middles`] holds: each key's start in one buffer, every table of a surface
/// the same length (its degrees' and dimension's), so keeping one moves no other and
/// emptying the memo keeps the buffer; and the enclosures likewise, each `D` intervals for
/// each partial of its order ([`BoxKey`]).
#[derive(Debug, Default)]
struct Held<const D: usize> {
    at: HashMap<MiddleKey, usize, FixedState>,
    tables: Vec<Ivl>,
    /// The generation of tables before `at`'s ([`Middles::read`]).
    old_at: HashMap<MiddleKey, usize, FixedState>,
    old_tables: Vec<Ivl>,
    boxes: HashMap<BoxKey<D>, usize, FixedState>,
    jets: Vec<Ivl>,
    /// The weight over each box where it is not proved positive, by [`BoxKey::weight`]. A caller
    /// halves such a box, and the next caller the same box again (issue #1855: on a round that
    /// matches curvature, whose weights vary sevenfold over one span, the boxes given up were
    /// half of all that were summed).
    unproved: HashMap<BoxKey<D>, Ivl, FixedState>,
}

/// What a [`Middles`] holds of a box.
enum Kept<const D: usize, const N: usize> {
    /// Its enclosure.
    Jet(SurfaceJet<[Ivl; D], N>),
    /// Its weight, not proved positive.
    Unproved(Ivl),
    /// Nothing. `screen` where some box of the surface has a weight not proved positive: only
    /// there is it worth summing the weight before the rest.
    Not { screen: bool },
}

/// What [`NurbsSurface::sums`] sums.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Lanes {
    /// The points and the weight.
    All,
    /// The weight alone.
    Weight,
    /// The points alone, over the bases the weight's sums left.
    Points,
}

/// What [`NurbsSurface::taylor`] and the quotient read besides the net, for one box: the
/// middle's key's parts (the spans, the middle's bits, which directions are one point wide
/// there; the orders follow from these and `N`), the box's bits, the order `N` and the point
/// taken about, as asked (a [`About::Middle`] point is the surface's at the middle, so it
/// follows from the rest). [`NurbsSurface::partials_over_piece`] over a box and
/// [`Expansion::partials_over`] over a box about the same middle are the same sums, bit for
/// bit, so they share a key.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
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

/// One word a field (the flags, the order and the kind of point packed into one), not the
/// derived hash's length prefixes and byte runs, about half the words (row PF4169): the
/// hash only places a key in the map, so what is found is unchanged.
impl<const D: usize> Hash for BoxKey<D> {
    fn hash<H: Hasher>(&self, h: &mut H) {
        let [su, sv] = self.span;
        h.write_usize(su);
        h.write_usize(sv);
        for w in self.at.iter().chain(&self.uv).chain(&self.about.1) {
            h.write_u64(*w);
        }
        let [fu, fv] = self.flat;
        let packed = u64::from(fu)
            | u64::from(fv) << 1
            | u64::from(self.about.0) << 2
            | (self.order as u64) << 8;
        h.write_u64(packed);
    }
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

    /// The key of the box's weight: the same whatever the order enclosed and the point taken
    /// about, for neither is read by `w^(0,0)`.
    const fn weight(self) -> Self {
        Self {
            order: 0,
            about: (0, [0; D]),
            ..self
        }
    }
}

/// The partials of a jet of order `N`, `a + b <= N`, `(N + 1)(N + 2) / 2` of them.
const fn partials(n: usize) -> usize {
    (n + 1) * (n + 2) / 2
}

/// What [`NurbsSurface::sums`] reads besides the net ([`Middles`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct MiddleKey {
    /// Whether the sums are taken about the piece's own first control point
    /// ([`NurbsSurface::near`]).
    near: bool,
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

/// As [`BoxKey`]'s hash: one word a field, the orders and flags packed into one.
impl Hash for MiddleKey {
    fn hash<H: Hasher>(&self, h: &mut H) {
        let [su, sv] = self.span;
        let [au, av] = self.at;
        let [ou, ov] = self.orders;
        let [fu, fv] = self.flat;
        h.write_usize(su);
        h.write_usize(sv);
        h.write_u64(au);
        h.write_u64(av);
        let packed = u64::from(fu)
            | u64::from(fv) << 1
            | u64::from(self.weight) << 2
            | u64::from(self.near) << 3
            | (ou as u64) << 8
            | (ov as u64) << 16;
        h.write_u64(packed);
    }
}

/// The most tables one generation of a [`Middles`] holds (two are kept, [`Held::put`]): a
/// bound on memory, not a tolerance, beyond the pin's `MIDDLE_MEMO_CAP`, `1 << 11` (row
/// PF3429). A biquadratic piece's table in three dimensions is 576 bytes, a bicubic one's
/// 1 KiB, so at most 32 MiB per surface. Measured on an app's dense nets (the Full check of
/// the aircraft records `Canopy` and `SweepHatch`): at the pin's cap 46% and 71% of the tables
/// summed were sums of a table emptied before (most of them asked again 2^11 to 2^14 tables
/// later); figures in docs/research/88 "check-cache-1".
const MIDDLES_CAP: usize = 1 << 14;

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
        let Ok(mut held) = self.held.try_lock() else {
            return false;
        };
        let n = hm.len();
        if let Some(t) = held.at.get(key).and_then(|&at| held.tables.get(at..at + n)) {
            hm.copy_from_slice(t);
            return true;
        }
        // A table of the previous generation, asked again: kept in the current one.
        let Some(t) = held
            .old_at
            .get(key)
            .and_then(|&at| held.old_tables.get(at..at + n))
        else {
            return false;
        };
        hm.copy_from_slice(t);
        held.put(*key, hm);
        true
    }

    /// Keeps `hm` for `key` ([`Held::put`]).
    fn keep(&self, key: MiddleKey, hm: &[Ivl]) {
        if let Ok(mut held) = self.held.try_lock() {
            held.put(key, hm);
        }
    }

    /// The enclosure kept for `key`, a box's of order `N`; `None` when none is kept (or the
    /// lock is held).
    fn enclosure<const N: usize>(&self, key: &BoxKey<D>) -> Kept<D, N> {
        let Ok(held) = self.held.try_lock() else {
            return Kept::Not { screen: false };
        };
        let at = held.boxes.get(key);
        let Some(kept) = at.and_then(|&at| held.jets.get(at..at + partials(N) * D)) else {
            return held.unproved(key);
        };
        // Laid out a by a, each b from 0 ([`Middles::keep_answer`]). The slots past `N`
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
        Kept::Jet(jet)
    }

    /// The weight kept for `key`'s box, where it is not proved positive.
    fn unproved<const N: usize>(&self, key: &BoxKey<D>) -> Kept<D, N> {
        (self.held.try_lock()).map_or(Kept::Not { screen: false }, |held| held.unproved(key))
    }

    /// Keeps what was found over `key`'s box: its enclosure, or its weight where that is what
    /// refused it. The enclosures, and the weights, are emptied first when they number
    /// [`BOXES_CAP`].
    fn keep_answer<const N: usize>(&self, key: BoxKey<D>, found: &Result<SurfaceJet<[Ivl; D], N>>) {
        let jet = match found {
            Ok(jet) => jet,
            Err(NurbsSurfaceError::Enclosure(EnclosureCause::WeightsNotPositive { weight })) => {
                if let Ok(mut held) = self.held.try_lock() {
                    if held.unproved.len() >= BOXES_CAP {
                        held.unproved.clear();
                    }
                    held.unproved.insert(key.weight(), *weight);
                }
                return;
            }
            Err(_) => return,
        };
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

impl<const D: usize> Held<D> {
    /// [`Middles::unproved`].
    fn unproved<const N: usize>(&self, key: &BoxKey<D>) -> Kept<D, N> {
        let screen = !self.unproved.is_empty();
        match screen.then(|| self.unproved.get(&key.weight())).flatten() {
            Some(&weight) => Kept::Unproved(weight),
            None => Kept::Not { screen },
        }
    }

    /// Keeps `hm` for `key` in the current generation; one that holds [`MIDDLES_CAP`] tables
    /// becomes the previous generation first, and the one before it is dropped.
    fn put(&mut self, key: MiddleKey, hm: &[Ivl]) {
        if self.at.len() >= MIDDLES_CAP {
            core::mem::swap(&mut self.at, &mut self.old_at);
            core::mem::swap(&mut self.tables, &mut self.old_tables);
            self.at.clear();
            self.tables.clear();
        }
        let at = self.tables.len();
        self.tables.extend_from_slice(hm);
        self.at.insert(key, at);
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

/// The part of `out` nearest to `read` taken out to hold it too; one of its own where none is
/// within `reach` of it.
fn take_out(out: &mut Vec<Ivl>, read: Ivl, reach: f64) {
    let apart = |w: &Ivl| (w.lo - read.hi).max(read.lo - w.hi);
    let nearest = out.iter_mut().min_by(|v, w| apart(v).total_cmp(&apart(w)));
    match nearest.filter(|w| apart(w) <= reach) {
        Some(w) => *w = w.hull(read),
        None => out.push(read),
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
    if !is_proved(w00) {
        return Err(unproved(w00));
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
                    let c = wv.get(i, j).unwrap_or(IZ).times_point(cka * cbj);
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

/// Whether the weight `w` is proved positive. NaN is not.
fn is_proved(w: Ivl) -> bool {
    w.lo.partial_cmp(&0.0) == Some(core::cmp::Ordering::Greater)
}

/// The error of a box whose weight is not proved positive.
const fn unproved(weight: Ivl) -> NurbsSurfaceError {
    NurbsSurfaceError::Enclosure(EnclosureCause::WeightsNotPositive { weight })
}

/// `w^(0,0)` over the box `uv` from the weight's sums in `hm` at `at`, `[ou, ov]` the orders
/// held: [`NurbsSurface::taylor`]'s sums for that one entry in its order, so its bits.
fn weight_over(lay: Layout, hm: &[Ivl], at: [f64; 2], [ou, ov]: [usize; 2], uv: [Ivl; 2]) -> Ivl {
    let st = lay.hm / ((lay.p + 1) * (lay.q + 1));
    // `(x - m)^i / i!` as [`powers`] gives them, from `i = 1`; none along a point.
    let terms = |flat: bool, t: Ivl, m: f64, most: usize| {
        let (d, mut prev) = (t - Ivl::from(m), Ivl::from(1.0));
        (1..=if flat { 0 } else { most }).map(move |i| {
            prev = prev * d * (Ivl::from(1.0) / Ivl::from(i as f64));
            prev
        })
    };
    let ([u, v], [um, vm], [point_u, point_v]) = (uv, at, point_at(uv, at));
    let row = |i: usize| {
        let w = |j: usize| get(hm, (i * (lay.q + 1) + j) * st + st - 1);
        (1..)
            .zip(terms(point_v, v, vm, ov))
            .fold(w(0), |x, (j, t)| x + w(j) * t)
    };
    (1..)
        .zip(terms(point_u, u, um, ou))
        .fold(row(0), |x, (i, t)| x + row(i) * t)
}

/// Whether each range of `uv` is the one point `at` of its direction.
fn point_at(uv: [Ivl; 2], at: [f64; 2]) -> [bool; 2] {
    let [u, v] = uv;
    let [um, vm] = at;
    [u.lo == um && u.hi == um, v.lo == vm && v.hi == vm]
}

/// `s[i]`, 0 outside.
#[inline]
fn get(s: &[Ivl], i: usize) -> Ivl {
    s.get(i).copied().unwrap_or(IZ)
}

/// The `D` coordinates from `s[at]` and the weight after them, 0 outside.
#[inline]
fn lanes_at<const D: usize>(s: &[Ivl], at: usize) -> ([Ivl; D], Ivl) {
    match s.get(at..).and_then(<[Ivl]>::split_first_chunk) {
        Some((x, rest)) => (*x, rest.first().copied().unwrap_or(IZ)),
        None => ([IZ; D], IZ),
    }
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

/// The end of the span `[U[span], U[span + 1]]` that `x` lies more than the span's length past:
/// `Some(false)` its start, `Some(true)` its end, `None` nearer or within it.
fn past(knots: &[f64], span: usize, x: f64) -> Option<bool> {
    let (lo, hi) = (knots.get(span)?, knots.get(span + 1)?);
    let length = hi - lo;
    if lo - x > length {
        Some(false)
    } else {
        (x - hi > length).then_some(true)
    }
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
    let n = n.min(p);
    let r1 = work.len();
    let w = p + 1;
    let (ndu, rest) = work.split_at_mut((w * w).min(r1));
    let (left, rest) = rest.split_at_mut(w.min(rest.len()));
    let (right, a) = rest.split_at_mut(w.min(rest.len()));
    let a = a.get_mut(..2 * w).unwrap_or_default();
    let of = Ivl::from;
    let uget = |s: &[Ivl], i: usize| s.get(i).copied().unwrap_or(IZ);
    let uset = |s: &mut [Ivl], i: usize, y: Ivl| {
        if let Some(e) = s.get_mut(i) {
            *e = y;
        }
    };
    let kget = |i: usize| knots.get(i).copied().unwrap_or(f64::NAN);
    uset(ndu, 0, of(1.0));
    for j in 1..=p {
        let lj = x - of(kget(k + 1 - j));
        let rj = of(kget(k + j)) - x;
        uset(left, j, lj);
        uset(right, j, rj);
        let mut saved = IZ;
        for r in 0..j {
            let denom = of(kget(k + r + 1)) - of(kget(k + 1 - j + r));
            uset(ndu, j * w + r, denom);
            let temp = uget(ndu, r * w + (j - 1)) / denom;
            uset(ndu, r * w + j, saved + uget(right, r + 1) * temp);
            saved = uget(left, j - r) * temp;
        }
        uset(ndu, j * w + j, saved);
    }
    for j in 0..=p {
        uset(ders, j, uget(ndu, j * w + p));
    }
    for r in 0..=p {
        let (mut s1, mut s2) = (0usize, 1usize);
        uset(a, 0, of(1.0));
        for kk in 1..=n {
            let mut dd = IZ;
            let pk = p - kk;
            let row_s1 = s1 * w;
            let row_s2 = s2 * w;
            let ndu_pk1 = (pk + 1) * w;
            if r >= kk {
                let rk = r - kk;
                let v = uget(a, row_s1) / uget(ndu, ndu_pk1 + rk);
                uset(a, row_s2, v);
                dd = v * uget(ndu, rk * w + pk);
            }
            let j1 = if r + 1 >= kk { 1 } else { kk - r };
            let j2 = if r <= pk + 1 { kk - 1 } else { p - r };
            for j in j1..=j2 {
                let idx_rkj = (r + j) - kk;
                let v = (uget(a, row_s1 + j) - uget(a, row_s1 + (j - 1)))
                    / uget(ndu, ndu_pk1 + idx_rkj);
                uset(a, row_s2 + j, v);
                dd = dd + v * uget(ndu, idx_rkj * w + pk);
            }
            if r <= pk {
                let v = (of(0.0) - uget(a, row_s1 + (kk - 1))) / uget(ndu, ndu_pk1 + r);
                uset(a, row_s2 + kk, v);
                dd = dd + v * uget(ndu, r * w + pk);
            }
            uset(ders, kk * w + r, dd);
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
        let row = kk * w;
        if let Some(drow) = ders.get_mut(row..row + w) {
            for slot in drow {
                *slot = *slot * scale;
            }
        }
        f *= (p - kk) as u128;
    }
}

mod tight;

#[cfg(test)]
mod tests;
