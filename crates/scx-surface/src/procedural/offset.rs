// Written for solidcorex. Apache-2.0.
//! [`Offset`]: a surface moved along its unit normal by a distance, held as its definition
//! `S(u, v) = place(B(±u, ±v) + d N(±u, ±v))`, `N = B_u x B_v / |B_u x B_v|` the base's normal
//! ([`Surface::normal`]'s), and a net fitted to it once by [`approximate`] (research 77 PK2,
//! research 55).
//!
//! The definition is the surface, as for [`InVolume`](super::InVolume): its uv is the base's
//! (each direction negated where the surface was reversed, which keeps the points and turns
//! the surface's own normal), so a face's pcurves carry over unchanged. A point, a jet and an
//! enclosure read the base and its first partials in one evaluation of the base in a dual
//! number ([`D1`]) over the caller's scalar, so an enclosure over a box is the interval
//! Taylor form research 55 certifies, cut at the base's breaks (a C¹ line of the base is
//! only Lipschitz for the offset, 55 §1). The fit's own enclosures over a box
//! ([`SurfaceFn::partials_over`], and at a box's centre [`SurfaceFn::partials_at`]) read the
//! base once in a box jet one order higher and take `B_u`, `B_v` as its exact partials, the
//! work of one reading of the base where a dual's slopes cost three (research 77).
//! For a base with an exact net they go to order 4 ([`SurfaceFn::partials_over_deep`]), and
//! the fit's net has a knot repeated to degree less one at each break of the base where it is
//! not three times differentiable ([`SurfaceFn::joints`]; 88 "PF655 as built"), and to its
//! degree where the base is only once differentiable, the offset then only continuous
//! ([`SurfaceFn::kinks`], the pin's `offset_knots`; PF1511).
//!
//! The net is FT7's certified fit over the box the caller names. Where the fit's search ends
//! within the aim, every point of the net over the box is within [`Offset::bound`] of the
//! definition; where it stops past the aim (its fixed cap, or a floor of the enclosures'
//! rounding), the offset is [`OffsetProof::Unproven`] with the bound the search reached,
//! still certified but past the aim (77 §1.3, 04 rows 43 and 93). The offset of a base whose
//! normal is not defined at a corner of the box or of a piece between its breaks (a pole) is
//! refused before the fold check, [`ProceduralError::NoNormal`]; at another point of the
//! fit's grid, by the fit (55 §3).
//!
//! # Self-intersection
//!
//! The offset is regular, and keeps the base's normal side, exactly where both
//! `1 - k1 d` and `1 - k2 d` are positive (`k1`, `k2` the principal curvatures along `N`).
//! With `m = B_u x B_v`, `W = |m|`, `E F G` the first fundamental form and
//! `L' = B_uu . m` (so `L' = W L`), `M'`, `N'`:
//!
//! - `Phi = W^4 - d W (E N' - 2 F M' + G L') + d^2 (L' N' - M'^2) = W^4 (1 - k1 d)(1 - k2 d)`;
//! - `Psi = W^3 - d (E N' - 2 F M' + G L') / 2 = W^3 (1 - (k1 + k2) d / 2)`.
//!
//! Both positive is both factors positive. [`Offset::new`] encloses `Phi` and `Psi` over the
//! box (the base read in a dual of a dual, cut at its breaks) and bisects: a piece whose
//! enclosures, natural or centred on its middle, are both above zero is clear; a piece whose
//! middle cannot be proved clear even as a point is refused,
//! [`ProceduralError::SelfIntersecting`] with that middle and the least radius of curvature
//! on the offset's side over the box, by the pin's search (`largest_wall_among`): the fold is
//! proved, the radius it names is sampled (`Owed::FoldWall`). Past [`MAX_FOLD_PIECES`] pieces
//! the offset is [`OffsetProof::Unproven`] at the first piece left undecided. Whether the
//! offset folds is decided without sampling.
//!
//! **A net base is asked the pin's test first** (row PF4321): `Phi`'s sign as one Bernstein
//! polynomial per patch of the box, quartered where not proved
//! ([`NurbsSurface::certify_offset_regular`], the pin's `certify_regular_on`, which is all the
//! pin asks). Proved there, and both factors positive at the box's middle (the box is
//! connected, so neither changes sign), the offset is clear without the enclosures above:
//! their dual-of-dual reads of the net, thousands of pieces on a slanted flat's blend net,
//! cost a shell of that disc more than the pin's whole operation, where the polynomial
//! answers in a few dozen patches. Not proved there (a fold, or a pole's band, which the
//! polynomial does not read), the enclosures decide as before.
//! A self-intersection that is not local (two far parts of the offset meeting) is not
//! decided here.
//!
//! # The box past the face
//!
//! Where the net is fitted over more than the fold check reads ([`Offset::regular_on`]: a
//! face's box grown by its margin, over its base continued past the face), the offset need
//! not be regular past `regular`, but it must be defined there: before
//! the fit a net base's normal is proved nonzero over the rest of `over` (a pole's band aside:
//! its factor gives the normal there)
//! ([`Surface::normal_unproved_in`]), else the offset is refused
//! [`ProceduralError::Unbounded`] at the first piece not proved (row PF3139). A continuation
//! that turns back on itself (a Ruled row of SolidCraft's form wall, run on along its end
//! tangent, flips its normal across a curve) leaves the fit cells with no finite enclosure at
//! any size: each fit halved them again, past 300 s, before it ended with that same cause.
//! Decided from the geometry, once, before the fit; no retry. The same under
//! [`Proofs::Defer`] (row PF3365): the pin's sampled fit reads points only, so across such a
//! curve its cells never take an infinite bound, but their sampled distances fall only as the
//! cells' widths (the offset point jumps across the curve), and each fit halved them again
//! towards the cap (SolidCraft's moved form shelled 0.8 mm in: 18 fits, 440 x 886 spans,
//! still 3e-3 past an aim of 5e-6, past 17 minutes). The check decides whether the offset
//! exists there, not how near a net comes to it, so it is no proof a deferred fit may skip.

use std::collections::VecDeque;
use std::sync::Arc;

use scx_num::Proofs;
use scx_num::budget::{Budget, Stop, Stopped};
use scx_num::cert::{Basis, Owed};
use scx_num::consts::EPS_REL;
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::math::{Affine, UnitVec3};
use scx_num::ring::Ring;
use scx_num::trig::{Ranged, Trig};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{
    About, Boundary, Net, NurbsSurface, NurbsSurfaceError, ParamAxis, PoleFactor, Regularity,
    SideOrigin, SmoothPole,
};

use super::base::{
    Depth, Top, base_eval, breaks, check_nesting, flipped, mapped_estimate, mapped_net, negated,
    placed, through_flip, unflipped,
};
use super::dual::D1;
use super::series::{self, Ser, SeriesPoint};
use super::{Definition, ProceduralError};
use crate::Surface;
use crate::approximate::{
    ApproximateError, Approximation, BoxJet, Ended, GiveUp, KeepCell, NetBound, NetCells,
    SurfaceAim, SurfaceFn, approximate, approximate_budgeted, approximate_by_pieces,
    approximate_by_pieces_budgeted, approximate_deferred, net_bound, net_bound_by_pieces, net_gap,
    net_gap_about, net_gap_by_pieces,
};
use crate::error::SurfaceError;

/// The pieces the fold check bisects the box into before the offset is
/// [`OffsetProof::Unproven`]. The analytic kinds' interval forms in their turn parameters
/// are loose (a torus's `W^2` spans a factor of two over a hundredth of a turn), so the
/// centred enclosure decides a margin of one half only below about a hundredth of a turn:
/// a quarter-turn square needs about 600 pieces, a whole torus about 16,000.
pub const MAX_FOLD_PIECES: usize = 1 << 16;

/// The depth an offset's base is read at from the top.
type Below = <Top as Depth>::Prev;

/// A surface moved along its normal by a distance: its definition and the net fitted to it
/// (module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct Offset {
    base: Surface,
    distance: f64,
    place: Affine,
    flip: [bool; 2],
    over: Extent2d,
    /// The box the fold check proved, within `over` ([`Offset::regular`]).
    regular: Extent2d,
    /// Whether the fold check proved only the face's part of `regular` ([`FaceRegion`]):
    /// pieces proved off the face were left out ([`Offset::on_region`]).
    on_region: bool,
    aim: f64,
    net: Arc<NurbsSurface<3>>,
    bound: f64,
    proof: OffsetProof,
    /// The base's smooth poles, each with its factor ([`PoleFactor`]).
    poles: Poles,
}

/// What a record states of an [`Offset`] beside its base, distance and net
/// ([`Offset::from_written`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OffsetWritten {
    /// The affine map applied after the offset ([`Offset::place`]).
    pub place: Affine,
    /// The aim the net was fitted within ([`Offset::aim`]).
    pub aim: f64,
    /// The bound the net is said to be within ([`Offset::bound`]).
    pub stated: f64,
    /// Why the fit that made the net stopped ([`OffsetProof::Unproven`]'s `ended`, or
    /// [`Ended::Within`] for a certified offset).
    pub ended: Ended,
    /// Whether the net was fitted under [`Proofs::Defer`] ([`OffsetProof::Deferred`]): its
    /// bound is then `stated`, an estimate the reader keeps and does not prove.
    pub deferred: bool,
}

/// What [`Offset::new`] proved.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum OffsetProof {
    /// The net is within the aim of the definition over the box and the offset has no fold
    /// there, both certified.
    Certified,
    /// One of the two is not proved (the net's bound still certified, past the aim).
    Unproven {
        /// Why the fit stopped ([`Ended::Within`] where it came within the aim).
        ended: Ended,
        /// Whether the box is proved free of folds.
        fold: Fold,
    },
    /// The net was fitted under [`Proofs::Defer`] by the pin's sampled rule
    /// ([`crate::approximate_deferred`], row PF2827): its bound ([`Offset::bound`]) is the
    /// fit's estimate, not a bound, owing [`Owed::OffsetFit`]. The fold check is proved as
    /// under [`Proofs::Prove`].
    Deferred {
        /// Why the fit stopped ([`Ended::Within`] where every cell stated within the aim).
        ended: Ended,
        /// Whether the box is proved free of folds.
        fold: Fold,
    },
}

/// The fold check's answer over the box.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Fold {
    /// Both factors `1 - k d` are proved positive over the box.
    Clear,
    /// The check stopped at [`MAX_FOLD_PIECES`] with the piece around `at` undecided.
    Undecided {
        /// The middle of the first undecided piece, in the base's uv.
        at: Point2,
    },
}

/// What [`Offset::fold_proof`] proved of the offset's fold: unlike [`Offset::fold_on`], which
/// refuses where a middle is not shown clear, each of the first two answers is a proof.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FoldProof {
    /// Both factors `1 - k d` are proved positive over the face's part of the box.
    Clear,
    /// One of the factors is proved zero or below at `at`, a point of the face.
    Folds {
        /// The point, in the base's uv.
        at: Point2,
    },
    /// Neither, when the search stopped at [`MAX_FOLD_PIECES`] with the piece around `at` open.
    Undecided {
        /// The middle of the first undecided piece, in the base's uv.
        at: Point2,
    },
}

/// Where a face lies in its surface's parameters, for the fold check
/// ([`Offset::regular_on`]): a trimmed face is only part of its parameter box, and its offset
/// is only that part's (the pin's `FaceRegion`, #20961, `offset/construction/sheets.rs`).
pub trait FaceRegion {
    /// Where the parameter box `piece` lies against the face: [`Place::Outside`] and
    /// [`Place::Inside`] only where proved, [`Place::Unknown`] otherwise.
    fn place(&self, piece: Extent2d) -> Place;
    /// Whether the parameter point `at` is proved on the face (inside it or on its boundary);
    /// `false` where that is not proved.
    fn contains(&self, at: Point2) -> bool;
    /// Whether every box is the face's ([`WholeBox`]): no piece is ever left out.
    fn is_whole(&self) -> bool {
        false
    }
}

/// Where a parameter box lies against a face ([`FaceRegion::place`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Place {
    /// No point of the box is on the face.
    Outside,
    /// Every point of the box is on the face.
    Inside,
    /// Neither is proved: the box may cross the face's boundary.
    Unknown,
}

/// The whole parameter box is the face (the pin's `WholeBox`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct WholeBox;

impl FaceRegion for WholeBox {
    fn place(&self, _: Extent2d) -> Place {
        Place::Inside
    }
    fn contains(&self, _: Point2) -> bool {
        true
    }
    fn is_whole(&self) -> bool {
        true
    }
}

impl OffsetProof {
    /// Whether both the bound within the aim and the absence of folds are proved.
    #[must_use]
    pub const fn is_certified(&self) -> bool {
        matches!(self, Self::Certified)
    }

    /// Whether the net's bound is a deferred estimate ([`OffsetProof::Deferred`]) that came
    /// within the aim, and the box is proved free of folds: what a caller under
    /// [`Proofs::Defer`] takes where one under [`Proofs::Prove`] takes
    /// [`OffsetProof::Certified`].
    #[must_use]
    pub const fn is_deferred_within(&self) -> bool {
        matches!(
            self,
            Self::Deferred {
                ended: Ended::Within,
                fold: Fold::Clear
            }
        )
    }

    /// The fold check's answer: [`Fold::Clear`] for a certified offset.
    #[must_use]
    pub const fn fold(&self) -> Fold {
        match *self {
            Self::Certified => Fold::Clear,
            Self::Unproven { fold, .. } | Self::Deferred { fold, .. } => fold,
        }
    }

    /// Why the fit stopped: [`Ended::Within`] for a certified offset.
    #[must_use]
    pub const fn ended(&self) -> Ended {
        match *self {
            Self::Certified => Ended::Within,
            Self::Unproven { ended, .. } | Self::Deferred { ended, .. } => ended,
        }
    }

    /// The basis of the net's bound where it was deferred ([`OffsetProof::Deferred`]):
    /// [`Basis::Deferred`] naming [`Owed::OffsetFit`].
    #[must_use]
    pub const fn deferred(&self) -> Option<Basis> {
        match self {
            Self::Deferred { .. } => Some(Basis::Deferred {
                owed: Owed::OffsetFit,
            }),
            _ => None,
        }
    }

    /// What a fit that stopped as `ended`, under `proofs`, with the fold check's answer
    /// `fold`, proved.
    const fn of(ended: Ended, fold: Fold, proofs: Proofs) -> Self {
        match (proofs.defers(), ended, fold) {
            (true, ..) => Self::Deferred { ended, fold },
            (false, Ended::Within, Fold::Clear) => Self::Certified,
            (false, ..) => Self::Unproven { ended, fold },
        }
    }
}

impl Offset {
    /// `base` moved by `distance` along its normal ([`Surface::normal`]'s side; negative
    /// moves against it), its net fitted within `aim` (in the model's units) over `over`, a
    /// box of the base's uv: a cubic B-spline net, its bound certified ([`approximate`]),
    /// after the fold check over the same box (module docs).
    ///
    /// # Errors
    ///
    /// `Refused`: [`ProceduralError::NotFinite`] for a distance not finite, and
    /// [`ProceduralError::SelfIntersecting`] where the offset folds over the box, and
    /// [`ProceduralError::NoNormal`] where the base has no normal at a corner of the box or of
    /// a piece between its breaks;
    /// [`ProceduralError::Nested`] (`Unsupported`) for a base holding [`super::base`]'s limit
    /// of offsets already; [`ProceduralError::Fit`] over the fit's refusals (an aim not
    /// finite and positive, a box not finite or with no width, a definition not finite on
    /// the fit's grid, as at a pole of the base), the budget (one unit per evaluation of the
    /// definition and per piece of the fold check) and the stop flag; and
    /// [`ProceduralError::NotWithin`] (`Exhausted`) where the fit's search stops with no
    /// finite bound.
    pub fn new(
        base: Surface,
        distance: Length,
        over: Extent2d,
        aim: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, ProceduralError> {
        Self::capped(
            base,
            distance,
            ([over, over], &WholeBox),
            (aim, Coarser::none(aim), Proofs::Prove),
            MAX_FOLD_PIECES,
            budget,
            stop,
        )
    }

    /// [`Offset::new`] with the net fitted over `over` and the fold check run over `regular`
    /// only, the part of `over` (taken where the two meet) the offset is asked to be regular
    /// on: a face's own box, where `over` is that box grown by its extension margin (row
    /// `PF1908`; the pin's fold test reads the face's box, `refuse_folding_offset`). Past
    /// `regular` the net is the definition to the bound, folded or not; [`Offset::proof`]
    /// and [`Offset::regular`] speak of `regular` alone.
    ///
    /// # Errors
    ///
    /// Under [`Proofs::Defer`] the net is fitted by the pin's sampled rule
    /// ([`crate::approximate_deferred`], row PF2827) and the offset is
    /// [`OffsetProof::Deferred`]; the fold check is proved either way.
    ///
    /// # Errors
    ///
    /// As [`Offset::new`]; [`ProceduralError::Fit`] with [`ApproximateError::Domain`] also
    /// where `regular` and `over` do not overlap with width; under either [`Proofs`],
    /// [`ProceduralError::Unbounded`] where the base's normal is not proved nonzero over
    /// `over` past `regular`, before any fit (module docs, "The box past the face").
    pub fn regular_on(
        base: Surface,
        distance: Length,
        over: Extent2d,
        (regular, region): (Extent2d, &dyn FaceRegion),
        (aim, proofs): (f64, Proofs),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, ProceduralError> {
        Self::regular_within(
            base,
            distance,
            over,
            (regular, region),
            (aim, Coarser::none(aim), proofs),
            budget,
            stop,
        )
    }

    /// [`Offset::regular_on`] where the operation allows a fit given up at `aim` to be fitted
    /// again within `coarser`'s (the pin's retry in
    /// `certified_offset_within` / `sampled_offset_within`, #33805, `Owed::PinRetry` on the
    /// caller's result; [`fit_floor`]): the offset keeps the aim it was fitted to
    /// ([`Offset::aim`]). [`Coarser::none`] is [`Offset::regular_on`].
    ///
    /// # Errors
    ///
    /// As [`Offset::regular_on`].
    pub fn regular_within(
        base: Surface,
        distance: Length,
        over: Extent2d,
        (regular, region): (Extent2d, &dyn FaceRegion),
        (aim, coarser, proofs): (f64, Coarser, Proofs),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, ProceduralError> {
        let (a, b) = (over.min(), over.max());
        let (c, e) = (regular.min(), regular.max());
        let regular = Extent2d::from_bounds(a.x.max(c.x), a.y.max(c.y), b.x.min(e.x), b.y.min(e.y))
            .ok_or(ProceduralError::Fit(ApproximateError::Domain))?;
        Self::capped(
            base,
            distance,
            ([over, regular], region),
            (aim, coarser, proofs),
            MAX_FOLD_PIECES,
            budget,
            stop,
        )
    }

    /// The fold check of [`Offset::regular_on`] alone, nothing fitted: whether `base` moved by
    /// `distance` along its normal folds over `regular`, there over the face's own part of it
    /// (`region`). The pin runs it on each face before an offset is built
    /// (`refuse_singular_or_folding_offset`, `offset_executive/p2.rs`, WR-718), so a caller
    /// that proves its result another way (a thicken's sweep) still names a fold as one.
    ///
    /// # Errors
    ///
    /// As [`Offset::new`]'s fold check: [`ProceduralError::NotFinite`],
    /// [`ProceduralError::SelfIntersecting`] where the offset folds on the face (its
    /// largest wall sampled, `Owed::FoldWall`), [`ProceduralError::NoNormal`], and the
    /// budget and stop as [`ProceduralError::Fit`].
    pub fn fold_on(
        base: &Surface,
        distance: Length,
        (regular, region): (Extent2d, &dyn FaceRegion),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Fold, ProceduralError> {
        let (base, poles, d) = fold_asked(base, distance, regular)?;
        fold(
            &base,
            &poles.factors,
            d,
            (regular, region),
            MAX_FOLD_PIECES,
            budget,
            stop,
        )
    }

    /// [`Offset::fold_on`] for a caller that refuses only what is proved to fold and owes the
    /// rest (row PF9117). `fold_on` refuses at a middle whose factors are not shown positive, and
    /// a distance a rounding short of the least radius is such a middle though nothing folds.
    /// Here a middle whose enclosure holds zero says nothing: its piece is split on, to the cap.
    ///
    /// # Errors
    ///
    /// [`ProceduralError::NotFinite`], [`ProceduralError::NoNormal`], and the budget and stop as
    /// [`ProceduralError::Fit`]; never [`ProceduralError::SelfIntersecting`].
    pub fn fold_proof(
        base: &Surface,
        distance: Length,
        (regular, region): (Extent2d, &dyn FaceRegion),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<FoldProof, ProceduralError> {
        let (base, poles, d) = fold_asked(base, distance, regular)?;
        let walked = walk(
            &base,
            &poles.factors,
            d,
            (regular, region),
            (MAX_FOLD_PIECES, Middle::Proved),
            budget,
            stop,
        )?;
        Ok(match walked {
            Walked::Clear => FoldProof::Clear,
            Walked::Undecided { at } => FoldProof::Undecided { at },
            Walked::Folds { at, .. } => FoldProof::Folds { at },
        })
    }

    /// The least radius `base` bends with on the side `distance` moves it to, over the face's own
    /// part (`region`) of `regular`, as read at samples and by a search from the least of them:
    /// the room a fold's refusal names ([`ProceduralError::SelfIntersecting`]), for a caller whose
    /// fold check ended undecided. Infinite where no sample bends that way. It proves nothing: a
    /// bend between the samples may be tighter, and where the surface bends alike every way rounding
    /// makes it tighter by a few 1e-8 of itself.
    ///
    /// Only points on the face count: with no fold proved there is no point to search from but the
    /// least sample on it.
    ///
    /// perf: a placement and 81 readings for each piece between the base's breaks and at most 240
    /// for the search, paid before the first; the stop is asked before each placement, each row of
    /// samples and each step of the search.
    ///
    /// # Errors
    ///
    /// [`ProceduralError::NotFinite`], [`ProceduralError::Unbounded`] for breaks that cannot be
    /// told, and the budget and stop as [`ProceduralError::Fit`].
    pub fn least_bend_read(
        base: &Surface,
        distance: Length,
        (regular, region): (Extent2d, &dyn FaceRegion),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, ProceduralError> {
        let (base, poles, d) = fold_asked(base, distance, regular)?;
        let cuts = |axis, lo: f64, hi: f64, along| {
            let mut c = vec![lo];
            c.extend(
                breaks(&base, axis, along).ok_or(ProceduralError::Unbounded { cell: regular })?,
            );
            c.push(hi);
            Ok::<_, ProceduralError>(c)
        };
        let (lo, hi) = (regular.min(), regular.max());
        let cu = cuts(ParamAxis::U, lo.x, hi.x, regular.x_interval())?;
        let cv = cuts(ParamAxis::V, lo.y, hi.y, regular.y_interval())?;
        let pieces = (cu.len() as u64 - 1) * (cv.len() as u64 - 1);
        budget
            .charge(pieces.saturating_mul(82).saturating_add(240))
            .map_err(|e| ProceduralError::Fit(ApproximateError::Exhausted(e)))?;
        let found = largest_wall(&base, &poles.factors, d, (&cu, &cv), (region, None), stop)?;
        Ok(found.map_or(f64::INFINITY, |(radius, _)| radius))
    }

    /// [`Offset::new`] (fitted over `over`, proved regular over `regular`, within it) with
    /// the fold check stopped at `cap` pieces: the tests reach the cap without the time
    /// [`MAX_FOLD_PIECES`] takes in a debug build.
    /// Whether the offset of a net `base` is defined over the box `over` past the face's box
    /// `regular`: the check [`Offset::regular_on`] makes before its fit (module docs, "The box
    /// past the face"; row PF3139), made alone, so a join that meets its creases on the
    /// implicit offsets before any fit (row PF5792) refuses an offset that does not exist past
    /// the face first, as the fit would have.
    ///
    /// # Errors
    ///
    /// [`ProceduralError::Unbounded`] with the first piece where the base's normal is not
    /// proved nonzero; [`ProceduralError::Fit`] with [`ApproximateError::Domain`] for a box not
    /// finite and wide, and for the budget and the stop.
    pub fn defined_over(
        base: &Surface,
        over: Extent2d,
        regular: Extent2d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), ProceduralError> {
        for b in [over, regular] {
            let (lo, hi) = (b.min(), b.max());
            let finite = [lo.x, lo.y, hi.x, hi.y].iter().all(|x| x.is_finite());
            if !(finite && lo.x < hi.x && lo.y < hi.y) {
                return Err(ProceduralError::Fit(ApproximateError::Domain));
            }
        }
        let base = opened(base.clone(), &over);
        if over == regular || base.exact_net().is_none() {
            return Ok(());
        }
        let poles = poles_of(&base, &over)?;
        defined_past(&base, &poles.factors, over, regular, budget, stop)
    }

    /// Whether the net [`Offset::new`] fits to an offset of `base` is only continuous, its
    /// tangent plane free to turn, across a knot line of `base` strictly inside `over` (a box
    /// of the base's uv): a line across which a partial of the base of order up to 2 steps by
    /// more than rounding ([`NurbsSurface::steps`]), where the fit takes a knot three times.
    /// The fit's own decision, read from the base before anything is fitted; `false` for a
    /// base that is no net, `true` where its lines there cannot be told. For choosing a route, never a
    /// premise of a bound.
    ///
    /// The exact offset is tangent continuous there. The net's two sides are fitted apart, each
    /// within the aim, so their tangent planes differ by about the aim over a span's length.
    #[must_use]
    pub fn creased(base: &Surface, over: Extent2d) -> bool {
        [
            (ParamAxis::U, over.x_interval()),
            (ParamAxis::V, over.y_interval()),
        ]
        .into_iter()
        .any(|(axis, along)| joints(base, axis, along).is_none_or(|(_, kinks)| !kinks.is_empty()))
    }

    /// The pin's implicit offset surface (`BSplineSurface::create_offset_surface`): `base`
    /// moved by `distance` along its normal over `over`, read from the definition alone.
    /// Nothing is fitted and no fold is checked: its net is the base's own over `over`, the
    /// seed a point's foot is found from (the foot of a point on the offset lies over its
    /// foot on the base), never a statement of where the offset lies, so its bound is
    /// unbounded and it is [`OffsetProof::Unproven`]. A join decides its meets on it before
    /// any net is fitted (row PF5792, the pin's order).
    ///
    /// # Errors
    ///
    /// [`ProceduralError::NotFinite`] for a distance not finite;
    /// [`ProceduralError::Fit`] with [`ApproximateError::Domain`] for a box not finite and
    /// wide or a base with no net; [`ProceduralError::Nested`] as [`Offset::new`].
    pub fn implicit(
        base: Surface,
        distance: Length,
        over: Extent2d,
    ) -> Result<Self, ProceduralError> {
        let d = distance.mm();
        if !d.is_finite() {
            return Err(ProceduralError::NotFinite);
        }
        check_nesting(&base, 1)?;
        let (lo, hi) = (over.min(), over.max());
        let finite = [lo.x, lo.y, hi.x, hi.y].iter().all(|x| x.is_finite());
        if !(finite && lo.x < hi.x && lo.y < hi.y) {
            return Err(ProceduralError::Fit(ApproximateError::Domain));
        }
        let base = opened(base, &over);
        let net = base
            .exact_net()
            .cloned()
            .ok_or(ProceduralError::Fit(ApproximateError::Domain))?;
        let poles = poles_of(&base, &over)?;
        Ok(Self {
            base,
            distance: d,
            place: Affine::IDENTITY,
            flip: [false, false],
            over,
            regular: over,
            on_region: false,
            aim: f64::INFINITY,
            net: Arc::new(net),
            bound: f64::INFINITY,
            proof: OffsetProof::Unproven {
                ended: Ended::Cap,
                fold: Fold::Undecided { at: over.mid() },
            },
            poles,
        })
    }

    fn capped(
        base: Surface,
        distance: Length,
        ([over, regular], region): ([Extent2d; 2], &dyn FaceRegion),
        (aim, coarser, proofs): (f64, Coarser, Proofs),
        cap: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, ProceduralError> {
        let d = distance.mm();
        if !d.is_finite() {
            return Err(ProceduralError::NotFinite);
        }
        check_nesting(&base, 1)?;
        // The fit's own refusals of the aim and the box, before the fold check spends on them.
        if !(aim.is_finite() && aim > 0.0) {
            return Err(ProceduralError::Fit(ApproximateError::Aim { within: aim }));
        }
        for b in [over, regular] {
            let (lo, hi) = (b.min(), b.max());
            let finite = [lo.x, lo.y, hi.x, hi.y].iter().all(|x| x.is_finite());
            if !(finite && lo.x < hi.x && lo.y < hi.y) {
                return Err(ProceduralError::Fit(ApproximateError::Domain));
            }
        }
        let base = opened(base, &over);
        let seams = smooth_seams(&base, &over, d, aim)?;
        let poles = poles_of(&base, &over)?;
        let fold = fold(
            &base,
            &poles.factors,
            d,
            (regular, region),
            cap,
            budget,
            stop,
        )?;
        // perf: one normal-cone pass over the fit box past the face (PF3139), at most +0.03%
        // on the margin cases measured under Prove (docs/research/88, "PF3139 as built"),
        // under Defer too since PF3365 ("PF3365 as built").
        if over != regular && base.exact_net().is_some() {
            defined_past(&base, &poles.factors, over, regular, budget, stop)?;
        }
        let def = Def {
            base: &base,
            distance: d,
            place: &Affine::IDENTITY,
            flip: [false, false],
            poles: &poles.factors,
        };
        let mut source = Source {
            seams,
            ..Source::new(def, over).map_err(ProceduralError::Fit)?
        };
        source.level =
            level_kinks(&base, &source.kinks, seams, budget, stop).map_err(ProceduralError::Fit)?;
        let aimed = SurfaceAim {
            within: aim,
            degrees: (3, 3),
        };
        let (fit, aim) = fit_within(&source, aimed, coarser, proofs, budget, stop)
            .map_err(ProceduralError::Fit)?;
        let mut bound = fit.bound.value();
        if !bound.is_finite() {
            // A cell with no finite enclosure is the definition's, not the fit's: named as
            // the cell where the offset is not proved defined (PF2625).
            if let Some(c) = fit.cells.iter().find(|c| !c.bound.value().is_finite()) {
                return Err(ProceduralError::Unbounded { cell: c.uv });
            }
            return Err(ProceduralError::NotWithin {
                bound,
                ended: fit.ended,
            });
        }
        let proof = OffsetProof::of(fit.ended, fold, proofs);
        // the definition is one point along a pole's side, and so is its net, written as that point: a
        // fit's own ends there are apart by its roundings (row `PF9135`)
        let mut net = fit.surface;
        if let Some((written, moved)) =
            net.with_sides_written(moved_poles(&poles.factors, d, &net.domain()))
        {
            let grown = scx_num::interval::round_up(bound + moved);
            // a fit within its aim stays so
            if grown <= aim || bound > aim {
                (net, bound) = (written, grown);
            }
        }
        Ok(Self {
            base,
            distance: d,
            place: Affine::IDENTITY,
            flip: [false, false],
            over,
            regular,
            on_region: !region.is_whole(),
            aim,
            net: Arc::new(net),
            bound,
            proof,
            poles,
        })
    }

    /// `base` moved by `distance` along its normal, its net the one given at the base's own
    /// parameters, which says it is within `stated` (in the model's units) of the offset: a
    /// net written with its definition, read back. Nothing is fitted. The statement is proved
    /// by the certificate a fit is accepted by ([`approximate`]), and the fold check is run,
    /// over the net's box.
    ///
    /// The bound is `stated` where the proof comes within it, and the proof's own where that
    /// stops past it without showing a point past it ([`OffsetProof::Unproven`]).
    ///
    /// A NURBS base is periodic in the directions it closes smoothly in
    /// ([`NurbsSurface::with_smooth_periods`]) and no others, whatever its periods were, where
    /// the net covers its whole domain: the offset's two sides of the cut are then one smooth
    /// surface, though the net's need not be.
    ///
    /// # Errors
    ///
    /// `Refused`: [`ProceduralError::NotFinite`] for a distance or a stated bound not finite or
    /// a bound below zero; [`ProceduralError::PastBase`] for a net past the base's domain;
    /// [`ProceduralError::NotAsStated`] for a net surely farther than `stated` from the offset;
    /// [`ProceduralError::SelfIntersecting`] and [`ProceduralError::NoNormal`] as
    /// [`Offset::new`]. [`ProceduralError::Nested`], [`ProceduralError::Fit`] over the budget,
    /// the stop flag and the net's enclosures, and [`ProceduralError::NotWithin`], as
    /// [`Offset::new`].
    pub fn from_net(
        base: Surface,
        distance: Length,
        net: NurbsSurface<3>,
        stated: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, ProceduralError> {
        let written = OffsetWritten {
            place: Affine::IDENTITY,
            aim: stated,
            stated,
            ended: Ended::Within,
            deferred: false,
        };
        Self::from_written(base, distance, net, written, budget, stop)
    }

    /// The offset a record holds (pin `OffsetDefinition::to_record` and its reader): `base`
    /// moved by `distance` along its normal and then by `written.place`, its net the one given
    /// at the base's own parameters (already placed), fitted within `written.aim` and said to
    /// be within `written.stated` of the definition. As [`Offset::from_net`], whose statement
    /// is proved again here against the placed definition, with the fold check over the net's
    /// box. The offset is [`OffsetProof::Certified`] only where the statement is proved, the
    /// box has no fold and the fit is said to have ended within its aim (`written.ended`): what
    /// is written can only take a certificate away, never give one.
    ///
    /// # Errors
    ///
    /// Those of [`Offset::from_net`]; also [`ProceduralError::NotFinite`] for an aim not
    /// finite and positive, or a place not finite.
    pub fn from_written(
        base: Surface,
        distance: Length,
        net: NurbsSurface<3>,
        written: OffsetWritten,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, ProceduralError> {
        let OffsetWritten {
            place,
            aim,
            stated,
            ended,
            deferred,
        } = written;
        let d = distance.mm();
        if !(d.is_finite() && stated.is_finite() && stated >= 0.0) {
            return Err(ProceduralError::NotFinite);
        }
        if !(aim.is_finite() && aim >= 0.0 && place.is_finite()) {
            return Err(ProceduralError::NotFinite);
        }
        check_nesting(&base, 1)?;
        let over = net.domain();
        let have = base.domain();
        for (axis, d, e) in [
            (ParamAxis::U, have.u, over.x_interval()),
            (ParamAxis::V, have.v, over.y_interval()),
        ] {
            if let ParamDomain::Bounded(b) = d
                && !(b.min() <= e.min() && e.max() <= b.max())
            {
                return Err(ProceduralError::PastBase { axis });
            }
        }
        let base = opened(base, &over);
        let poles = poles_of(&base, &over)?;
        let fold = fold(
            &base,
            &poles.factors,
            d,
            (over, &WholeBox),
            MAX_FOLD_PIECES,
            budget,
            stop,
        )?;
        let def = Def {
            base: &base,
            distance: d,
            place: &place,
            flip: [false, false],
            poles: &poles.factors,
        };
        let net = net.opened([true, true]);
        if deferred {
            // A deferred net's bound is an estimate the record carries as it was made: it is
            // kept, owing its proof, and not proved here (research 99 §5, row PF2827).
            return Ok(Self {
                base: closed(base, &over),
                distance: d,
                place,
                flip: [false, false],
                over,
                regular: over,
                on_region: false,
                aim,
                net: Arc::new(net),
                bound: stated,
                proof: OffsetProof::Deferred { ended, fold },
                poles,
            });
        }
        let proved = Source::new(def, over)
            .map_err(ProceduralError::Fit)?
            .bound(&net, stated, budget, stop)
            .map_err(ProceduralError::Fit)?;
        let bound = proved.bound;
        if proved.past {
            return Err(ProceduralError::NotAsStated { stated, bound });
        }
        if !bound.is_finite() {
            return Err(ProceduralError::NotWithin {
                bound,
                ended: Ended::Floor,
            });
        }
        let within = bound <= stated;
        let bound = if within { stated } else { bound };
        let ended = if within { ended } else { Ended::Floor };
        let proof = OffsetProof::of(ended, fold, Proofs::Prove);
        Ok(Self {
            base: closed(base, &over),
            distance: d,
            place,
            flip: [false, false],
            over,
            regular: over,
            on_region: false,
            aim,
            net: Arc::new(net),
            bound,
            proof,
            poles,
        })
    }

    /// The surface offset.
    #[must_use]
    pub const fn base(&self) -> &Surface {
        &self.base
    }

    /// The distance along the base's normal, before [`Offset::place`].
    #[must_use]
    pub const fn distance(&self) -> Length {
        Length::from_mm(self.distance)
    }

    /// The affine map applied after the offset ([`Affine::IDENTITY`] until the surface is
    /// transformed): under a map that is not a similarity the surface is the exact image of
    /// the offset, not an offset of the base's image.
    #[must_use]
    pub const fn place(&self) -> &Affine {
        &self.place
    }

    /// Whether each direction `[u, v]` runs against the base's.
    #[must_use]
    pub const fn flip(&self) -> [bool; 2] {
        self.flip
    }

    /// The box the net covers, in this surface's uv.
    #[must_use]
    pub const fn over(&self) -> Extent2d {
        self.over
    }

    /// The box the fold check ran over, in this surface's uv: [`Offset::over`] but for an
    /// offset made by [`Offset::regular_on`], where it is the part asked to be regular.
    #[must_use]
    pub const fn regular(&self) -> Extent2d {
        self.regular
    }

    /// Whether the fold check proved only a face's part of [`Offset::regular`]
    /// ([`Offset::regular_on`] with a [`FaceRegion`] other than [`WholeBox`]): the offset may
    /// fold over the rest of that box.
    #[must_use]
    pub const fn on_region(&self) -> bool {
        self.on_region
    }

    /// The aim the net was fitted within.
    #[must_use]
    pub const fn aim(&self) -> f64 {
        self.aim
    }

    /// The fitted net, over [`Offset::over`].
    #[must_use]
    pub fn net(&self) -> &NurbsSurface<3> {
        &self.net
    }

    /// [`Self::net`] as the shared value held: the procedural surface over this definition
    /// holds the same `Arc` (AR-6).
    #[must_use]
    pub const fn shared_net(&self) -> &Arc<NurbsSurface<3>> {
        &self.net
    }

    /// The bound of the net's gap from the definition at the same `uv`, over the net's box:
    /// certified, every rounding included (past the aim where [`Offset::proof`] says so); for
    /// a [`OffsetProof::Deferred`] net, the sampled rule's stated estimate, not proved.
    #[must_use]
    pub const fn bound(&self) -> f64 {
        self.bound
    }

    /// What the definition itself rests on without proof: [`Owed::LegacyPole`] where the base has a pole
    /// in the box only by estimate (row `PF7215`), or is an offset that rests on one. The net's bound
    /// ([`Self::bound`], [`Self::proof`]) is its distance from the surface so defined, and says nothing
    /// of this.
    #[must_use]
    pub fn rests_on(&self) -> Option<Owed> {
        if self.poles.estimated {
            return Some(Owed::LegacyPole);
        }
        self.base.rests_on()
    }

    /// What was proved when the offset was made.
    #[must_use]
    pub const fn proof(&self) -> OffsetProof {
        self.proof
    }

    /// The point and partials to order 2 over every `(u, v)` in `uv`, certified, from the
    /// definition cut at its base's breaks (the fit's own enclosures, through the base's
    /// partials, [`crate::approximate::jet_of`]); `None` where a part is not enclosed.
    pub(crate) fn defining_jet(&self, uv: Extent2d) -> Option<crate::patch::Jet> {
        crate::approximate::jet_of(&Source::enclosing(self.def(), uv)?, uv)
    }

    /// Whether its first partials are proved continuous inside its domain, wherever its normal
    /// is enclosed: an analytic base, or a net twice differentiable by its knots alone. Every
    /// knot line strictly inside is read, however near an end ([`joints`] skips those, and
    /// decides by rounding), and none may be where one copy of a closed net meets the next. A
    /// procedural base's own joins are not read, so it is not shown.
    pub(crate) fn shown_smooth(&self) -> bool {
        let n = match &self.base {
            Surface::Procedural(_) => return false,
            Surface::Nurbs(n) => n,
            _ => return true,
        };
        let [fu, fv] = self.flip;
        [
            (ParamAxis::U, self.over.x_interval(), fu),
            (ParamAxis::V, self.over.y_interval(), fv),
        ]
        .into_iter()
        .all(|(axis, along, flip)| {
            let along = if flip { along.negated() } else { along };
            let k = n.knot_vector(axis);
            let (a, b) = k.ends();
            n.knot_lines(axis, along.min(), along.max())
                .is_some_and(|mut lines| {
                    lines.all(|l| l.own != a && l.own != b && l.times + 2 <= k.degree())
                })
        })
    }

    /// [`Offset::defining_jet`] of a net base's offset, for
    /// [`Procedural::offset_jet_over`](crate::Procedural::offset_jet_over): `None` for any other
    /// base, and for a box of no width on an inner break of the base, whose far side it would
    /// not hold.
    pub(crate) fn jet_beside(&self, uv: Extent2d) -> Option<crate::patch::Jet> {
        self.base.exact_net()?;
        let (lo, hi) = (uv.min(), uv.max());
        let [fu, fv] = self.flip;
        // Read over the two floats beside `a`: no other break lies between them.
        let on = |axis, along: Extent1d, a: f64, b: f64, flip| -> Option<bool> {
            if a != b || a <= along.min() || a >= along.max() {
                return Some(false);
            }
            let about = Extent1d::new(a.next_down(), a.next_up())?;
            let at = through_flip(about, flip, |o| breaks(&self.base, axis, o))?;
            Some(at.contains(&a))
        };
        if on(ParamAxis::U, self.over.x_interval(), lo.x, hi.x, fu)?
            || on(ParamAxis::V, self.over.y_interval(), lo.y, hi.y, fv)?
        {
            return None;
        }
        self.defining_jet(uv)
    }

    /// `S_u` and `S_v` over every `(u, v)` in `uv`, certified: the definition's first partials
    /// in a box jet (the base's second, through its normal) on each part of `uv` cut at the
    /// base's breaks (as [`Offset::defining_jet`] cuts it), the hull of the parts; `None`
    /// where a part's is not finite (the base's normal not proved clear of zero). A search for
    /// an interior extreme reads them to prove a cell monotone ([`crate::Surface::along`]):
    /// without them its range stops at the net's bound and every cell near the extreme is
    /// halved to the depth cap (PF5291).
    pub(crate) fn slopes_over(&self, uv: Extent2d) -> Option<(Vec3<Ivl>, Vec3<Ivl>)> {
        let src = Source::enclosing(self.def(), uv)?;
        let cuts = |axis: ParamAxis, lo: f64, hi: f64| {
            let mut c = vec![lo];
            c.extend(
                src.breaks(axis)
                    .iter()
                    .copied()
                    .filter(|&k| lo < k && k < hi),
            );
            c.push(hi);
            c
        };
        let (lo, hi) = (uv.min(), uv.max());
        let (cu, cv) = (
            cuts(ParamAxis::U, lo.x, hi.x),
            cuts(ParamAxis::V, lo.y, hi.y),
        );
        let def = self.def();
        let mut out: Option<(Vec3<Ivl>, Vec3<Ivl>)> = None;
        for u in cu.windows(2) {
            for v in cv.windows(2) {
                let (&[u0, u1], &[v0, v1]) = (u, v) else {
                    continue;
                };
                let j: SurfaceJet<[Ivl; 3], 1> =
                    BoxJet::partials(&def.jet::<3, 3, 2>(Ivl::new(u0, u1), Ivl::new(v0, v1)));
                let at = |i, k| j.get(i, k).map(|[x, y, z]| Vec3::new(x, y, z));
                let (su, sv) = (at(1, 0)?, at(0, 1)?);
                let finite = |w: Vec3<Ivl>| w.x.is_finite() && w.y.is_finite() && w.z.is_finite();
                if !(finite(su) && finite(sv)) {
                    return None;
                }
                out = Some(out.map_or((su, sv), |(a, b)| (a.hull(su), b.hull(sv))));
            }
        }
        out
    }

    /// A net of the definition over `over` alone (a box of this surface's uv inside
    /// [`Offset::over`]) fitted within `within`, its certified bound and why the search
    /// stopped: the same fit as [`Offset::new`]'s, the base's breaks, joints and kinks inside
    /// the box its own, through the surface's flips, and no seam (row `PF2045`: a corner patch
    /// on the offset reads its partials along a side, which the whole net, aimed at the
    /// resolution, holds only to its bound over its cells' size). The fold check is not run
    /// again: the offset was checked over its box when it was made ([`Offset::proof`]). The
    /// cap bounds the work; nothing else stops the fit.
    ///
    /// # Errors
    ///
    /// [`ProceduralError::Fit`] over the fit's refusals (a box not finite or with no width, a
    /// definition not finite on it).
    pub(crate) fn fit_over(
        &self,
        over: Extent2d,
        within: f64,
    ) -> Result<(NurbsSurface<3>, f64, Ended), ProceduralError> {
        let fit = Source::new(self.def(), over)
            .map_err(ProceduralError::Fit)?
            .fit(
                &SurfaceAim {
                    within,
                    degrees: (3, 3),
                },
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .map_err(ProceduralError::Fit)?;
        Ok((fit.surface, fit.bound.value(), fit.ended))
    }

    fn def(&self) -> Def<'_> {
        Def {
            base: &self.base,
            distance: self.distance,
            place: &self.place,
            flip: self.flip,
            poles: &self.poles.factors,
        }
    }

    /// `S(u, v)` in any [`Trig`] scalar: a point in `f64`, an enclosure over a box in
    /// [`Ivl`] (each direction cut at the base's breaks), a procedural base read at depth
    /// `N` ([`Depth`]).
    pub(crate) fn eval_at<T: Trig, N: Depth>(&self, u: T, v: T) -> Point3<T> {
        self.def().eval::<T, N>(u, v, [Approach::Above; 2])
    }

    /// The partials `S^(i,j)`, `i + j <= D`, from the definition, on the pieces `side` picks
    /// at a break; NaN past order [`MAX`](super::series::MAX).
    pub(crate) fn jet<const D: usize>(
        &self,
        uv: Point2,
        side: [Approach; 2],
    ) -> SurfaceJet<Vec3, D> {
        if D == 1 && self.has_moved_jet() {
            let (at, sides) = self.base_at(uv, side);
            if let Some(j) = self.moved_jet(at, sides, &self.base.jet::<2>(at, sides)) {
                return SurfaceJet::from_fn(|i, k| {
                    j.get(i, k).unwrap_or_else(|| Vec3::splat(f64::NAN))
                });
            }
        }
        series::jet::<D>(&(self.def(), side), uv)
    }

    /// Whether [`Offset::jet`] to first order is read from its base's jet to second order
    /// ([`Offset::moved_jet`]): a net's or an analytic base's. A procedural base is read in series.
    pub(crate) const fn has_moved_jet(&self) -> bool {
        !matches!(self.base, Surface::Procedural(_))
    }

    /// The base's parameters and sides that `uv` and `side` are read at.
    pub(crate) fn base_at(&self, uv: Point2, side: [Approach; 2]) -> (Point2, [Approach; 2]) {
        let [fu, fv] = self.flip;
        let ((u, su), (v, sv)) = (flipped(uv.x, side[0], fu), flipped(uv.y, side[1], fv));
        (Point2::new(u, v), [su, sv])
    }

    /// The point and first partials from the base's jet `b` to second order at its parameters
    /// `at`, read on `sides` ([`Offset::base_at`]); `None` on a pole's band, whose normal is its
    /// factor's. With `m = B_u x B_v` and `n = m / |m|`, `n_i = (m_i - n (n . m_i)) / |m|` for
    /// `m_u = B_uu x B_v + B_u x B_uv` and `m_v = B_uv x B_v + B_u x B_vv`.
    // perf: one reading of the base's six partials, where the series read the base's point in
    // duals of series: every partial's product with every other, at each control point (PF12031).
    pub(crate) fn moved_jet(
        &self,
        at: Point2,
        sides: [Approach; 2],
        b: &SurfaceJet<Vec3, 2>,
    ) -> Option<SurfaceJet<Vec3, 1>> {
        if pole_at(&self.poles.factors, [at.x, at.y], sides).is_some() {
            return None;
        }
        let (bu, bv) = (b.get(1, 0)?, b.get(0, 1)?);
        let (buu, buv, bvv) = (b.get(2, 0)?, b.get(1, 1)?, b.get(0, 2)?);
        let m = bu.cross(bv);
        let len = m.length();
        let n = m / len;
        let turned = |mi: Vec3| (mi - n * n.dot(mi)) / len;
        let nu = turned(buu.cross(bv) + bu.cross(buv));
        let nv = turned(buv.cross(bv) + bu.cross(bvv));
        let d = self.distance;
        let signed = |x: Vec3, flip: bool| if flip { -x } else { x };
        let [fu, fv] = self.flip;
        let (p, pu, pv) = (
            b.point() + n * d,
            signed(bu + nu * d, fu),
            signed(bv + nv * d, fv),
        );
        let (p, pu, pv) = if self.place == Affine::IDENTITY {
            (p, pu, pv)
        } else {
            let a = &self.place;
            let along = |x: Vec3| a.x_axis() * x.x + a.y_axis() * x.y + a.z_axis() * x.z;
            (along(p) + a.translation_part(), along(pu), along(pv))
        };
        Some(SurfaceJet::from_fn(|i, k| match (i, k) {
            (0, 0) => p,
            (1, 0) => pu,
            _ => pv,
        }))
    }

    /// The point and first partials at `uv` read from `side`, enclosed (row `PF2951`): each
    /// interval holds the exact value, so its far end's distance from any reading bounds that
    /// reading's error, rounding included. A direction is read at `uv` itself inside a span of a
    /// net base, else over the one-unit box on its side of `uv` (inward at the net's edge): a box
    /// ending on a knot line holds its own side's partials there
    /// ([`NurbsSurface::partials_over`]), so a break reads one piece. Unplaced or placed alike
    /// (the placement is in the enclosure).
    #[must_use]
    pub fn partials_enclosed(&self, uv: Point2, side: [Approach; 2]) -> SurfaceJet<[Ivl; 3], 1> {
        // perf: off every knot of a net one piece holds the point, whose own enclosure lies in the
        // one-unit box's and takes no Taylor sum over the box (PF12031).
        let inside = |axis: ParamAxis, t: f64, flip: bool| {
            let Surface::Nurbs(n) = &self.base else {
                return false;
            };
            let t = if flip { -t } else { t };
            let (knots, (lo, hi)) = (n.knots(axis), n.knot_vector(axis).ends());
            let next = knots.partition_point(|&k| k < t);
            self.poles.factors.is_empty()
                && lo < t
                && t < hi
                && knots.get(next).is_some_and(|&k| k > t)
        };
        let one = |t: f64, side: Approach, (lo, hi): (f64, f64), inside: bool| {
            if inside {
                return Ivl::from(t);
            }
            let above = match side {
                Approach::Above => t < hi,
                Approach::Below => t <= lo,
            };
            if above {
                Ivl::new(t, t.next_up())
            } else {
                Ivl::new(t.next_down(), t)
            }
        };
        let (o, [su, sv]) = (self.over, side);
        let [fu, fv] = self.flip;
        let u = one(
            uv.x,
            su,
            (o.x_min(), o.x_max()),
            inside(ParamAxis::U, uv.x, fu),
        );
        let v = one(
            uv.y,
            sv,
            (o.y_min(), o.y_max()),
            inside(ParamAxis::V, uv.y, fv),
        );
        BoxJet::partials(&self.def().jet::<2, 3, 2>(u, v))
    }

    /// A certified bound of the net's gap from the definition at the same parameters, over the
    /// net's whole box, whatever [`Offset::bound`] states: [`Offset::from_net`]'s certificate on
    /// every cell of the net, each within [`Offset::aim`] where that is proved and as tight as
    /// it comes elsewhere (row PF7071). Infinite where a cell has none. It reads the offset
    /// alone, so two asks give the same number for the same work.
    ///
    /// # Errors
    ///
    /// The budget's, the stop's and the net's enclosures'.
    pub(crate) fn net_gap(
        &self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, ApproximateError> {
        let source = Source::new(self.def(), self.net.domain())?;
        match source.polynomial(&self.net, self.aim) {
            Some((polynomial, apart, within)) => {
                let gap = net_gap_by_pieces(&source, &polynomial, within, budget, stop)?;
                Ok(outward(gap, apart))
            }
            None => net_gap(&source, &self.net, self.aim, budget, stop),
        }
    }

    /// The pieces [`Offset::net_gap_about`] proves one by one; `None` where the net has none.
    pub(crate) fn net_cells(&self) -> Option<NetCells> {
        NetCells::of(
            &Source::new(self.def(), self.net.domain()).ok()?,
            &*self.net,
        )
        .ok()
    }

    /// [`Offset::net_gap`] over the cells of the net that meet one of `boxes` alone (row PF7877):
    /// how far the net lies from the definition at the parameters in them, the largest of the
    /// cells' bounds, each taken through `keep` ([`net_gap_about`]).
    ///
    /// # Errors
    ///
    /// As [`Offset::net_gap`].
    pub(crate) fn net_gap_about(
        &self,
        cells: (&NetCells, &[Extent2d]),
        keep: &KeepCell<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, ApproximateError> {
        let source = Source::new(self.def(), self.net.domain())?;
        match source.polynomial(&self.net, self.aim) {
            Some((polynomial, apart, within)) => {
                let whole: &KeepCell<'_> =
                    &|at, budget, prove| keep(at, budget, &mut |b| Ok(outward(prove(b)?, apart)));
                net_gap_about(
                    &source,
                    true,
                    &polynomial,
                    cells,
                    within,
                    whole,
                    budget,
                    stop,
                )
            }
            None => net_gap_about(
                &source, false, &self.net, cells, self.aim, keep, budget, stop,
            ),
        }
    }

    /// The base, and the box of its own parameters that `uv` is.
    pub(crate) fn on_base(&self, uv: Extent2d) -> Option<(&Surface, Extent2d)> {
        Some((&self.base, unflipped(uv, self.flip)?))
    }

    /// The nets the base's smooth poles are read on, at most one a side.
    pub(crate) fn pole_factors(&self) -> impl Iterator<Item = &NurbsSurface<3>> {
        self.poles.factors.iter().map(PoleFactor::factor)
    }

    /// A certified box of the offset over `uv`: its base's box there ([`Surface::box_over`])
    /// moved by the distance along the base's unit normal, enclosed over the same box
    /// ([`Surface::normal_over`]; any direction where that has none or holds zero), and placed.
    /// Read from the definition alone, never from the fitted net.
    /// A patch of a net is bisected at most `cuts` times.
    pub(crate) fn moved_box(&self, uv: Extent2d, cuts: u32) -> Option<Extent3d> {
        let (base, over) = self.on_base(uv)?;
        let b = base.box_cut(over, cuts)?;
        let n = base
            .normal_cut(over, cuts)
            .map_or([Ivl::new(-1.0, 1.0); 3], |m| unit_over([m.x, m.y, m.z]));
        let d = Ivl::from(self.distance);
        let p = Point3::new(
            Ivl::new(b.min().x, b.max().x) + d * n[0],
            Ivl::new(b.min().y, b.max().y) + d * n[1],
            Ivl::new(b.min().z, b.max().z) + d * n[2],
        );
        let p = if self.place == Affine::IDENTITY {
            p
        } else {
            placed(&self.place, p)
        };
        Extent3d::from_bounds(p.x.lo, p.y.lo, p.z.lo, p.x.hi, p.y.hi, p.z.hi)
    }

    /// A box holding, for every `(u, v)` in `uv`, a positive multiple of the surface's normal
    /// `S_u x S_v`: the base's own there, as `B_u x B_v (1 - k1 d)(1 - k2 d)` is the offset's
    /// and both factors are positive where it does not fold (module docs). Each reversal turns
    /// it, and the placement takes it by its cofactors, for any map.
    ///
    /// The factors' signs are the fold check's inside the box it cleared whole
    /// ([`Offset::regular`]). Elsewhere on the net's box (past the face, or where the check left
    /// out pieces off a face, [`Offset::on_region`]) the offset may fold, and its normal then
    /// runs against the base's (row PF7328): `uv` is asked the check's own test of a piece. So is
    /// a box of no width on the cleared box's border where the base breaks ([`one_sided`]).
    ///
    /// `None` past the net's box, where the check left a fold undecided, where neither proves
    /// both factors positive over the whole of `uv`, and where the base's normal is not enclosed
    /// (a base that is itself an offset answers by the same rule).
    pub(crate) fn normal_direction_over(&self, uv: Extent2d) -> Option<Vec3<Ivl>> {
        let clear = self.proof.fold() == Fold::Clear;
        let (lo, hi) = (uv.min(), uv.max());
        let holds = |b: &Extent2d| b.contains_point(lo, 0.0) && b.contains_point(hi, 0.0);
        if !clear || !holds(&self.over) {
            return None;
        }
        let [fu, fv] = self.flip;
        let on = |f: bool, a: f64, b: f64| if f { (-b, -a) } else { (a, b) };
        let own = |b: &Extent2d| {
            let (lo, hi) = (b.min(), b.max());
            let ((u0, u1), (v0, v1)) = (on(fu, lo.x, hi.x), on(fv, lo.y, hi.y));
            Extent2d::from_bounds(u0, v0, u1, v1)
        };
        let over = own(&uv)?;
        let proved = !self.on_region
            && holds(&self.regular)
            && !one_sided(&self.base, over, own(&self.regular)?, own(&self.over)?);
        // perf: past the proved box, one shape enclosure for each of the base's pieces in `uv`.
        if !proved
            && !unfolded(
                &self.base,
                &self.poles.factors,
                self.distance,
                over,
                own(&self.over)?,
            )
        {
            return None;
        }
        let n = self.base.normal_direction_over(over)?;
        let n = if fu == fv { n } else { -n };
        if self.place == Affine::IDENTITY {
            return Some(n);
        }
        let lift = |a: Vec3| Vec3::new(Ivl::from(a.x), Ivl::from(a.y), Ivl::from(a.z));
        let [x, y, z] = [
            self.place.x_axis(),
            self.place.y_axis(),
            self.place.z_axis(),
        ]
        .map(lift);
        Some(y.cross(z) * n.x + z.cross(x) * n.y + x.cross(y) * n.z)
    }

    /// A blend's support for a chamfer along a closed edge on this offset, where the pin
    /// swaps one in (`OffsetDefinition::closed_chamfer_support`): the offset of a NURBS
    /// extrusion whose section closes smoothly, read through a net whose two ends' normals
    /// differ by more than `tolerance` once moved by the distance. The net is a cubic Hermite
    /// interpolant of the exact section at the net's knots along it, each break with its own
    /// one-sided derivatives, swept as the base is; its last row and tangent are its first's,
    /// by the definition's period, so it closes exactly and smoothly. It is proved within this
    /// offset's own bound by the certificate a fit is accepted by ([`net_bound`]), its spans
    /// halved until it is, as the pin's; that bound is returned with it.
    ///
    /// `None` where the pin keeps the offset: not an extrusion's, placed or flipped, a section
    /// that does not close smoothly (a corner at the cut), or a net whose ends agree.
    ///
    /// # Errors
    ///
    /// [`ProceduralError::NotWithin`] where no net of up to [`MAX_SUPPORT_SPANS`] spans is
    /// proved within the bound; [`ProceduralError::Net`] and [`ProceduralError::Fit`] from its
    /// building and its certificate (the budget, the stop flag).
    pub fn closed_chamfer_support(
        &self,
        tolerance: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(NurbsSurface<3>, f64)>, ProceduralError> {
        let Surface::Nurbs(base) = &self.base else {
            return Ok(None);
        };
        if self.place != Affine::IDENTITY || self.flip != [false, false] {
            return Ok(None);
        }
        let Some(sec) = extrusion_axis(base) else {
            return Ok(None);
        };
        if base.period(sec).is_none() || base.domain() != self.over {
            return Ok(None);
        }
        let (u, v) = (self.over.x_interval(), self.over.y_interval());
        let ((s0, s1), (t0, t1)) = match sec {
            ParamAxis::U => ((u.min(), u.max()), (v.min(), v.max())),
            ParamAxis::V => ((v.min(), v.max()), (u.min(), u.max())),
        };
        let uv = |s: f64, t: f64| match sec {
            ParamAxis::U => Point2::new(s, t),
            ParamAxis::V => Point2::new(t, s),
        };
        let mid = 0.5 * (t0 + t1);
        // The fitted net's two ends: where their normals agree the rail has one end vertex.
        let net = Surface::Nurbs(self.net.clone());
        let side = [Approach::Above; 2];
        let (Some(n0), Some(n1)) = (net.normal(uv(s0, mid), side), net.normal(uv(s1, mid), side))
        else {
            return Ok(None);
        };
        let at = self.jet::<1>(uv(s0, mid), side).point();
        let station = 1e-9 * at.length().max(1.0);
        if (n0.as_vec() - n1.as_vec()).length() * self.distance.abs() <= tolerance.min(station) {
            return Ok(None);
        }
        let d = |j: &SurfaceJet<Vec3, 1>| match sec {
            ParamAxis::U => j.get(1, 0),
            ParamAxis::V => j.get(0, 1),
        };
        let jet = |s: f64, a: Approach| {
            let j = self.jet::<1>(
                uv(s, t0),
                if sec == ParamAxis::U {
                    [a, Approach::Above]
                } else {
                    [Approach::Above, a]
                },
            );
            Some((j.point(), d(&j)?)).filter(|(p, q)| p.is_finite() && q.is_finite())
        };
        let (Some((first, tangent)), Some((last, end_tangent))) =
            (jet(s0, Approach::Above), jet(s1, Approach::Below))
        else {
            return Ok(None);
        };
        // A crease has two true rail ends: the exact section closes smoothly, or the pin keeps it.
        let near = 128.0 * f64::EPSILON;
        let unit = |v: Vec3| v.normalized().map(UnitVec3::as_vec);
        let smooth = (first - last).length() <= near * (1.0 + first.length())
            && matches!((unit(tangent), unit(end_tangent)), (Some(a), Some(b)) if (a - b).length() <= near);
        if !smooth {
            return Ok(None);
        }
        let sweep = self.jet::<0>(uv(s0, t1), side).point() - first;
        let mut breaks: Vec<f64> = self
            .net
            .knot_vector(sec)
            .breakpoints()
            .map(|(t, _)| t)
            .collect();
        breaks.dedup();
        let Ok(source) = Source::new(self.def(), self.over) else {
            return Ok(None);
        };
        let mut proved = f64::INFINITY;
        while breaks.len() <= MAX_SUPPORT_SPANS + 1 {
            let mut section = vec![first];
            let mut knots = vec![s0; 4];
            let last_pair = breaks.len().saturating_sub(2);
            for (i, pair) in breaks.windows(2).enumerate() {
                let &[a, b] = pair else { continue };
                let Some((pa, da)) = (if i == 0 {
                    Some((first, tangent))
                } else {
                    jet(a, Approach::Above)
                }) else {
                    return Ok(None);
                };
                // the period: the last break is the first, point and tangent
                let Some((pb, db)) = (if i == last_pair {
                    Some((first, tangent))
                } else {
                    jet(b, Approach::Below)
                }) else {
                    return Ok(None);
                };
                let h = (b - a) / 3.0;
                section.extend([pa + da * h, pb - db * h, pb]);
                knots.extend([b; 3]);
            }
            knots.push(s1);
            let candidate = extruded(&section, sweep, knots, (t0, t1), sec)?;
            let got = net_bound(&source, &candidate, self.bound, budget, stop)
                .map_err(ProceduralError::Fit)?;
            proved = got.bound;
            if !got.past && got.bound <= self.bound {
                return Ok(Some((candidate, got.bound)));
            }
            if breaks.len() > MAX_SUPPORT_SPANS / 2 + 1 {
                break;
            }
            let mut finer = vec![s0];
            for pair in breaks.windows(2) {
                if let &[a, b] = pair {
                    let m = 0.5 * (a + b);
                    if !(a < m && m < b) {
                        break;
                    }
                    finer.extend([m, b]);
                }
            }
            if finer.len() <= breaks.len() {
                break;
            }
            breaks = finer;
        }
        Err(ProceduralError::NotWithin {
            bound: proved,
            ended: Ended::Floor,
        })
    }

    /// The base's domain, each flipped direction negated.
    pub(crate) fn domain(&self) -> UvDomain {
        #[cfg(test)]
        super::base::visits::note([1, 0]);
        let d = self.base.domain();
        let [fu, fv] = self.flip;
        UvDomain::new(
            if fu { negated(d.u) } else { d.u },
            if fv { negated(d.v) } else { d.v },
        )
    }

    /// The same surface run the other way along `axis`, `S'(-u, v) = S(u, v)`: the direction
    /// flipped (the points kept, the surface's normal turned), the net reversed exactly, its
    /// box negated, the bound and the proof kept.
    pub(crate) fn reversed(&self, axis: ParamAxis) -> Self {
        let [fu, fv] = self.flip;
        let flip = match axis {
            ParamAxis::U => [!fu, fv],
            ParamAxis::V => [fu, !fv],
        };
        let negated = |b: Extent2d| {
            let (lo, hi) = (b.min(), b.max());
            match axis {
                ParamAxis::U => Extent2d::from_bounds(-hi.x, lo.y, -lo.x, hi.y),
                ParamAxis::V => Extent2d::from_bounds(lo.x, -hi.y, hi.x, -lo.y),
            }
            .unwrap_or(b)
        };
        Self {
            flip,
            over: negated(self.over),
            regular: negated(self.regular),
            net: Arc::new(self.net.reversed(axis)),
            ..self.clone()
        }
    }

    /// The image under `a`, on the same uv: the placement composed, the net's control
    /// points mapped and the bound grown by the map's norm and the mapped points' rounding,
    /// with no refit; the proof kept (an invertible map keeps a regular surface regular).
    ///
    /// # Errors
    ///
    /// [`SurfaceError::MapNotFinite`]; [`SurfaceError::Nurbs`] where a mapped point
    /// overflows; [`SurfaceError::Procedural`] with [`ProceduralError::NotFinite`] where the
    /// grown bound is not finite.
    pub(crate) fn transformed(&self, a: &Affine) -> Result<Self, SurfaceError> {
        // a deferred net's bound is an estimate no reader proves again (row PF4513)
        let (net, bound) = if matches!(self.proof, OffsetProof::Deferred { .. }) {
            mapped_estimate(&self.net, self.bound, a)?
        } else {
            mapped_net(&self.net, self.bound, a)?
        };
        Ok(Self {
            place: *a * self.place,
            net: Arc::new(net),
            bound,
            ..self.clone()
        })
    }
}

/// `base` as an offset over `over` reads it: a net without its period in a direction the box
/// does not leave its domain in. A period says the points meet at the cut, not the normals.
/// Where the net has an edge there the offset's two sides are apart, and the side at the
/// domain's end is the last piece's, not the first one's a period on.
fn opened(base: Surface, over: &Extent2d) -> Surface {
    let Surface::Nurbs(n) = &base else {
        return base;
    };
    let d = n.domain();
    let inside = |axis, have: Extent1d, e: Extent1d| {
        n.period(axis).is_some() && have.min() <= e.min() && e.max() <= have.max()
    };
    let open = [
        inside(ParamAxis::U, d.x_interval(), over.x_interval()),
        inside(ParamAxis::V, d.y_interval(), over.y_interval()),
    ];
    if open == [false; 2] {
        return base;
    }
    Surface::Nurbs(Arc::new(NurbsSurface::clone(n).opened(open)))
}

/// `base`, a net without its periods, with those it closes smoothly in, where `over` is its
/// whole domain ([`Offset::from_net`]).
fn closed(base: Surface, over: &Extent2d) -> Surface {
    match base {
        Surface::Nurbs(n) if n.domain() == *over => Surface::Nurbs(n.with_smooth_periods()),
        other => other,
    }
}

/// The directions in which `base`, opened over `over` ([`opened`]), closes on itself smoothly
/// ([`NurbsSurface::with_smooth_periods`]) where `over` holds its whole turn, however much of
/// the other direction it holds (row PF12341: a post's wall trimmed at a cap), with its
/// normals either side of the seam close enough that its offset by `d` meets itself there
/// within half the aim ([`NurbsSurface::seam_normals_within`], row `PF3567`): the offset
/// closes so there too, and its net is fitted closed across that seam
/// ([`SurfaceFn::seams`]; the pin's `seam_meets`, `offset::construction::sheets`). A seam
/// whose offset opens by more is fitted open, each side to its own definition.
///
/// # Errors
///
/// [`ProceduralError::Net`] for a base whose Bezier patches cannot be read.
fn smooth_seams(
    base: &Surface,
    over: &Extent2d,
    d: f64,
    aim: f64,
) -> Result<[bool; 2], ProceduralError> {
    let Surface::Nurbs(n) = base else {
        return Ok([false; 2]);
    };
    let d_n = n.domain();
    let (u, v) = (
        [d_n.x_interval(), over.x_interval()],
        [d_n.y_interval(), over.y_interval()],
    );
    let whole = |[all, part]: [Extent1d; 2]| all == part;
    let inside = |[all, part]: [Extent1d; 2]| all.min() <= part.min() && part.max() <= all.max();
    let full = [whole(u) && inside(v), whole(v) && inside(u)];
    if full == [false; 2] {
        return Ok([false; 2]);
    }
    let periodic = Arc::clone(n).with_smooth_periods();
    let mut seams = [false; 2];
    for ((seam, axis), full) in (seams.iter_mut().zip([ParamAxis::U, ParamAxis::V])).zip(full) {
        *seam = full
            && periodic.period(axis).is_some()
            && n.seam_normals_within(axis, d, aim)
                .map_err(ProceduralError::Net)?;
    }
    Ok(seams)
}

/// The most spans along the section a closed chamfer's support is halved to
/// ([`Offset::closed_chamfer_support`]), as the pin's sheets.
pub const MAX_SUPPORT_SPANS: usize = 1024;

/// The section's axis of an extrusion's net: degree 1 with two rows of points in one
/// direction only (the rulings of [`NurbsSurface::ruling_pairs`], the one reading of a ruled
/// net), polynomial, each ruling the first one's vector to within rounding.
fn extrusion_axis(n: &NurbsSurface<3>) -> Option<ParamAxis> {
    let lin = |a: ParamAxis| n.degree(a) == 1 && n.knot_vector(a).point_count() == 2;
    if (lin(ParamAxis::U) && lin(ParamAxis::V)) || n.is_rational() {
        return None;
    }
    let pairs = n.ruling_pairs()?;
    // rulings across the two rows along u, (0, k) to (1, k): the section runs along v
    let sec = match pairs.first()? {
        [(0, _), (1, _)] => ParamAxis::V,
        _ => ParamAxis::U,
    };
    let p = n.points();
    let ends = |[a, b]: [(usize, usize); 2]| Some((*p.get(a.0, a.1)?, *p.get(b.0, b.1)?));
    let step = |a: [f64; 3], b: [f64; 3]| [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let (a0, b0) = ends(*pairs.first()?)?;
    let w = step(a0, b0);
    pairs
        .into_iter()
        .all(|pair| {
            ends(pair).is_some_and(|(a, b)| {
                let q = step(a, b);
                let scale = 1.0 + a.iter().chain(&b).fold(0.0_f64, |m, x| m.max(x.abs()));
                q.iter()
                    .zip(&w)
                    .all(|(x, y)| (x - y).abs() <= 64.0 * f64::EPSILON * scale)
            })
        })
        .then_some(sec)
}

/// The cubic section `section` on `knots`, swept linearly by `sweep` over `t` along the other
/// axis: an extrusion's net, the section along `sec`.
fn extruded(
    section: &[Vec3],
    sweep: Vec3,
    knots: Vec<f64>,
    (t0, t1): (f64, f64),
    sec: ParamAxis,
) -> Result<NurbsSurface<3>, ProceduralError> {
    let bad = |axis| move |cause| ProceduralError::Net(NurbsSurfaceError::BadKnots { axis, cause });
    let s = KnotVector::new(3, knots).map_err(bad(sec))?;
    let t = KnotVector::new(1, vec![t0, t0, t1, t1]).map_err(bad(match sec {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    }))?;
    let at = |p: Vec3, j: usize| {
        let q = if j == 0 { p } else { p + sweep };
        [q.x, q.y, q.z]
    };
    let n = section.len();
    let (net, u, v) = match sec {
        ParamAxis::U => (
            Net::new(
                n,
                2,
                section.iter().flat_map(|&p| [at(p, 0), at(p, 1)]).collect(),
            ),
            s,
            t,
        ),
        ParamAxis::V => (
            Net::new(
                2,
                n,
                (0..2)
                    .flat_map(|j| section.iter().map(move |&p| at(p, j)))
                    .collect(),
            ),
            t,
            s,
        ),
    };
    let net = net.map_err(ProceduralError::Net)?;
    NurbsSurface::new(u, v, net, None).map_err(ProceduralError::Net)
}

/// The definition alone, borrowed: what the fit reads before the value is built.
#[derive(Clone, Copy)]
struct Def<'a> {
    base: &'a Surface,
    distance: f64,
    place: &'a Affine,
    flip: [bool; 2],
    poles: &'a [PoleFactor],
}

/// The smooth poles of an offset's base ([`poles_of`]).
#[derive(Debug, Clone, PartialEq)]
struct Poles {
    /// Each pole's factor, an estimated one's among them.
    factors: Arc<[PoleFactor]>,
    /// Whether the band of one read by estimate meets the box ([`SmoothPole::Estimated`]): what is
    /// read of the offset there owes [`Owed::LegacyPole`].
    estimated: bool,
}

/// The net the poles of a base are read on, and its smooth poles as they are known: for the offset
/// ([`poles_of`]) and for what an offset would rest on ([`has_estimated_pole`]) alike. `None` for a base
/// that is no net.
fn smooth_poles_of(base: &Surface) -> Option<(&NurbsSurface<3>, Vec<SmoothPole>)> {
    let net = base.exact_net()?;
    Some((net, net.smooth_poles()))
}

/// Whether an offset of `base` over a box that reaches it reads a pole by estimate
/// ([`SmoothPole::Estimated`]), which only a side marked [`SideOrigin::Older`] has.
pub(crate) fn has_estimated_pole(base: &Surface) -> bool {
    base.exact_net()
        .is_some_and(|n| n.side_origins().contains(&SideOrigin::Older))
        && smooth_poles_of(base)
            .is_some_and(|(_, poles)| poles.iter().any(|p| matches!(p, SmoothPole::Estimated(_))))
}

/// The smooth poles of a base whose points are a net ([`smooth_poles_of`]), for the offset over `over`.
///
/// # Errors
///
/// [`ProceduralError::PoleUnstated`] where `over` reaches a side that is one point only to rounding
/// and nothing says whether it is a point (row `PF7215`): the pole's normal and the short edge's own
/// can be any angle apart.
fn poles_of(base: &Surface, over: &Extent2d) -> Result<Poles, ProceduralError> {
    let (mut factors, mut estimated) = (Vec::new(), false);
    let Some((net, poles)) = smooth_poles_of(base) else {
        return Ok(Poles {
            factors: factors.into(),
            estimated,
        });
    };
    let have = net.domain();
    for pole in poles {
        match pole {
            SmoothPole::Known(p) => factors.push(p),
            SmoothPole::Estimated(p) => {
                let (lo, hi) = match p.across() {
                    ParamAxis::U => (over.x_min(), over.x_max()),
                    ParamAxis::V => (over.y_min(), over.y_max()),
                };
                let (a, b) = p.band();
                estimated |= lo <= b && a <= hi;
                factors.push(p);
            }
            SmoothPole::Unstated(side) => {
                let reached = match side {
                    Boundary::UMin => over.x_min() <= have.x_min(),
                    Boundary::UMax => over.x_max() >= have.x_max(),
                    Boundary::VMin => over.y_min() <= have.y_min(),
                    Boundary::VMax => over.y_max() >= have.y_max(),
                };
                if reached {
                    return Err(ProceduralError::PoleUnstated { side });
                }
            }
        }
    }
    Ok(Poles {
        factors: factors.into(),
        estimated,
    })
}

/// The point each side of a net over `over` is, by [`Boundary::ALL`]'s order, where the base's side there
/// is one of `poles`: the pole moved by `d` along its normal.
fn moved_poles(poles: &[PoleFactor], d: f64, over: &Extent2d) -> [Option<[f64; 3]>; 4] {
    Boundary::ALL.map(|side| {
        let (across, at) = match side {
            Boundary::UMin => (ParamAxis::U, over.x_min()),
            Boundary::UMax => (ParamAxis::U, over.x_max()),
            Boundary::VMin => (ParamAxis::V, over.y_min()),
            Boundary::VMax => (ParamAxis::V, over.y_max()),
        };
        let pole = poles
            .iter()
            .find(|p| p.across() == across && p.end() == at)?;
        let ([_, _, n], [x, y, z]) = (pole.frame(), pole.apex());
        Some([x + d * n[0], y + d * n[1], z + d * n[2]])
    })
}

/// [`Surface::pole_normal`].
pub(crate) fn pole_normal(s: &Surface, uv: Point2) -> Result<Option<UnitVec3>, ProceduralError> {
    if let Surface::Procedural(p) = s
        && let Definition::Offset(o) = p.definition()
    {
        // the base's, turned where the offset is run the other way along one direction, and placed
        let [fu, fv] = o.flip;
        let at = Point2::new(if fu { -uv.x } else { uv.x }, if fv { -uv.y } else { uv.y });
        let Some(n) = pole_normal(&o.base, at)? else {
            return Ok(None);
        };
        let e = n.as_vec().any_perp().as_vec();
        let f = n.as_vec().cross(e);
        let turned = o.place.apply_vec(e).cross(o.place.apply_vec(f));
        return Ok(if fu == fv { turned } else { -turned }.normalized());
    }
    let Some((net, poles)) = smooth_poles_of(s) else {
        return Ok(None);
    };
    let have = net.domain();
    let on = |side: Boundary| match side {
        Boundary::UMin => uv.x <= have.x_min(),
        Boundary::UMax => uv.x >= have.x_max(),
        Boundary::VMin => uv.y <= have.y_min(),
        Boundary::VMax => uv.y >= have.y_max(),
    };
    for pole in poles {
        match pole {
            SmoothPole::Known(p) | SmoothPole::Estimated(p) => {
                if on(side_of(&p)) {
                    let [_, _, n] = p.frame();
                    return Ok(Vec3::from_array(n).normalized());
                }
            }
            SmoothPole::Unstated(side) => {
                if on(side) {
                    return Err(ProceduralError::PoleUnstated { side });
                }
            }
        }
    }
    Ok(None)
}

/// The side of its net a pole is.
fn side_of(pole: &PoleFactor) -> Boundary {
    let (lo, _) = pole.band();
    match (pole.across(), pole.end() <= lo) {
        (ParamAxis::U, true) => Boundary::UMin,
        (ParamAxis::U, false) => Boundary::UMax,
        (ParamAxis::V, true) => Boundary::VMin,
        (ParamAxis::V, false) => Boundary::VMax,
    }
}

/// [`Surface::is_smooth_pole`].
pub(crate) fn is_smooth_pole(s: &Surface, side: Boundary) -> Result<bool, ProceduralError> {
    if let Surface::Procedural(p) = s
        && let Definition::Offset(o) = p.definition()
    {
        // the base's side, the other one where the offset is run the other way across it
        let [fu, fv] = o.flip;
        return is_smooth_pole(
            &o.base,
            match side {
                Boundary::UMin if fu => Boundary::UMax,
                Boundary::UMax if fu => Boundary::UMin,
                Boundary::VMin if fv => Boundary::VMax,
                Boundary::VMax if fv => Boundary::VMin,
                side => side,
            },
        );
    }
    let Some((_, poles)) = smooth_poles_of(s) else {
        return Ok(false);
    };
    for pole in poles {
        match pole {
            SmoothPole::Known(p) | SmoothPole::Estimated(p) if side_of(&p) == side => {
                return Ok(true);
            }
            SmoothPole::Unstated(at) if at == side => {
                return Err(ProceduralError::PoleUnstated { side });
            }
            _ => {}
        }
    }
    Ok(false)
}

/// The one pole whose band holds the box `uv` of the base's uv, if one does.
fn pole_at<T: Ranged>(
    poles: &[PoleFactor],
    uv: [T; 2],
    side: [Approach; 2],
) -> Option<&PoleFactor> {
    let mut held = poles.iter().filter(|p| p.holds(uv, side));
    let one = held.next()?;
    held.next().is_none().then_some(one)
}

impl Def<'_> {
    /// `place(B + d N)` at the base's `(±u, ±v)`, the base read on the pieces `side` picks at
    /// a break and, if procedural, at depth `N`.
    fn eval<T: Trig, N: Depth>(&self, u: T, v: T, side: [Approach; 2]) -> Point3<T> {
        let [fu, fv] = self.flip;
        let (bu, su) = flipped(u, side[0], fu);
        let (bv, sv) = flipped(v, side[1], fv);
        let (b, m) = if let Some(pole) = pole_at(self.poles, [bu, bv], [su, sv]) {
            // On a pole's band the normal is the factor's `m~` (module docs of [`scx_nurbs_surface::pole_factor`]).
            let b = base_eval::<T, N>(self.base, bu, bv, [su, sv]);
            let r = pole.factor().point_over([D1::u(bu), D1::v(bv)], [su, sv]);
            let c = match pole.across() {
                ParamAxis::U => D1::u(bu),
                ParamAxis::V => D1::v(bv),
            };
            let l = pole.lambda(c);
            let m = pole.reduced(
                r.map(|x| x.v),
                r.map(|x| x.du),
                r.map(|x| x.dv),
                [l.v, l.du, l.dv],
            );
            (b, m)
        } else {
            let b = base_eval::<D1<T>, N>(self.base, D1::u(bu), D1::v(bv), [su, sv]);
            let m = cross([b.x.du, b.y.du, b.z.du], [b.x.dv, b.y.dv, b.z.dv]);
            (Point3::new(b.x.v, b.y.v, b.z.v), m)
        };
        let len = (m[0].sqr() + m[1].sqr() + m[2].sqr()).sqrt();
        let d = T::lift(self.distance);
        // Each component of a unit vector is in [-1, 1]: a free tightening of an enclosure.
        let n = m.map(|c| (c / len).clip(-1.0, 1.0));
        let p = Point3::new(b.x + d * n[0], b.y + d * n[1], b.z + d * n[2]);
        if *self.place == Affine::IDENTITY {
            p
        } else {
            placed(self.place, p)
        }
    }
}

/// The components of `m / |m|` for every `m` in the box. Each is `x / sqrt(x^2 + r)`, `r` the
/// other two's squares: it rises with `x`, and falls in size with `r`, so its ends are at ends of
/// both. (`x` over a length read from the same box has `x` in it twice: on a flat face, where the
/// other two are 0, that is as wide as the normal's length varies, and this is 1.)
fn unit_over(m: [Ivl; 3]) -> [Ivl; 3] {
    let [x, y, z] = m.map(Ivl::sqr);
    let at = |x: f64, r: f64| {
        let x = Ivl::from(x);
        (x / (x.sqr() + Ivl::from(r)).sqrt()).clip(-1.0, 1.0)
    };
    let one = |c: Ivl, r: Ivl| {
        let r = Ivl::new(r.lo.max(0.0), r.hi);
        let hi = at(c.hi, if c.hi >= 0.0 { r.lo } else { r.hi }).hi;
        let lo = at(c.lo, if c.lo >= 0.0 { r.hi } else { r.lo }).lo;
        if lo <= hi {
            Ivl::new(lo, hi)
        } else {
            Ivl::new(-1.0, 1.0)
        }
    };
    [one(m[0], y + z), one(m[1], z + x), one(m[2], x + y)]
}

/// The offset read on the pieces `side` picks, for [`Offset::jet`].
impl SeriesPoint for (Def<'_>, [Approach; 2]) {
    fn point<const W: usize>(&self, u: Ser<f64, W>, v: Ser<f64, W>) -> Point3<Ser<f64, W>> {
        self.0.eval::<Ser<f64, W>, Below>(u, v, self.1)
    }
}

impl Def<'_> {
    /// [`eval`](Self::eval) over the box `u x v` in an order-`V - 1` box jet (`W = V + 1`),
    /// the base read once in an order-`W - 1` jet (a net's partials to order `N >= W - 1`) and `B_u`, `B_v` its exact partials, in
    /// place of an order-`V - 1` dual's carried slopes: the work of one base reading, not
    /// three.
    fn jet<const N: usize, const W: usize, const V: usize>(
        &self,
        u: Ivl,
        v: Ivl,
    ) -> [BoxJet<V>; 3] {
        let [fu, fv] = self.flip;
        let b = if let Some(j) = net_partials::<N>(self.base, u, v, self.flip) {
            let at = |i, k, c: usize| {
                j.get(i, k)
                    .and_then(|x| x.get(c).copied())
                    .unwrap_or_else(Ivl::whole)
            };
            [0, 1, 2].map(|c| BoxJet::<W>::from_partials(|i, k| at(i, k, c)))
        } else {
            let (bu, su) = flipped(BoxJet::<W>::variable(u, 0), Approach::Above, fu);
            let (bv, sv) = flipped(BoxJet::<W>::variable(v, 1), Approach::Above, fv);
            let b = base_eval::<BoxJet<W>, Below>(self.base, bu, bv, [su, sv]);
            [b.x, b.y, b.z]
        };
        let m = self
            .pole_normal::<W, V>(u, v)
            .unwrap_or_else(|| cross(b.map(|x| x.partial::<V>(0)), b.map(|x| x.partial::<V>(1))));
        // The partials are in the offset's (u, v): a flip turns its axis's slope, and with
        // it the cross product, which [`eval`](Self::eval) reads in the base's.
        let m = if fu == fv { m } else { m.map(|c| -c) };
        let d = BoxJet::lift(self.distance);
        let len2 = m[0].sqr() + m[1].sqr() + m[2].sqr();
        // The deep enclosures (`V = 5`, `partials_over_deep`) read `1 / |m~|` by its own
        // series (`BoxJet::recip_sqrt`): one composition where the root and its reciprocal
        // took two, and no wider than their quotient. The cheaper ones keep the quotient,
        // each `c * (1 / len)` as `c / len` is: their bits set the cells' ranks, so the
        // knots, and the series there moved them both ways (88 "offset-fit-cert-6 slice 1
        // as built": a biquadratic's offset 18 by 18 spans -> 22 by 22).
        let r = if V > 4 {
            len2.recip_sqrt()
        } else {
            BoxJet::lift(1.0) / len2.sqrt()
        };
        let n = m.map(|c| (c * r).clip(-1.0, 1.0));
        let p = Point3::new(
            b[0].to_order::<V>() + d * n[0],
            b[1].to_order::<V>() + d * n[1],
            b[2].to_order::<V>() + d * n[2],
        );
        let p = if *self.place == Affine::IDENTITY {
            p
        } else {
            placed(self.place, p)
        };
        [p.x, p.y, p.z]
    }
}

impl Def<'_> {
    /// `m~` over the box `u x v` in an order-`V - 1` box jet, its partials in the offset's
    /// (u, v), where a pole's band holds the box and its factor's partials are enclosed; `None`
    /// otherwise.
    fn pole_normal<const W: usize, const V: usize>(
        &self,
        u: Ivl,
        v: Ivl,
    ) -> Option<[BoxJet<V>; 3]> {
        let [fu, fv] = self.flip;
        let (bu, su) = flipped(u, Approach::Above, fu);
        let (bv, sv) = flipped(v, Approach::Above, fv);
        let pole = pole_at(self.poles, [bu, bv], [su, sv])?;
        let j = nurbs_partials::<W>(pole.factor(), u, v, self.flip)?;
        let at = |i, k, c: usize| {
            j.get(i, k)
                .and_then(|x| x.get(c).copied())
                .unwrap_or_else(Ivl::whole)
        };
        let r = [0, 1, 2].map(|c| BoxJet::<W>::from_partials(|i, k| at(i, k, c)));
        let c = match pole.across() {
            ParamAxis::U => flipped(BoxJet::<W>::variable(u, 0), Approach::Above, fu).0,
            ParamAxis::V => flipped(BoxJet::<W>::variable(v, 1), Approach::Above, fv).0,
        };
        let l = pole.lambda(c);
        Some(pole.reduced(
            r.map(BoxJet::to_order::<V>),
            r.map(|x| x.partial::<V>(0)),
            r.map(|x| x.partial::<V>(1)),
            [l.to_order::<V>(), l.partial::<V>(0), l.partial::<V>(1)],
        ))
    }
}

fn cross<T: Ring>(a: [T; 3], b: [T; 3]) -> [T; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot<T: Ring>(a: [T; 3], b: [T; 3]) -> T {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The base's partials to second order over `(u, v)` in `T`, read in a dual of a dual:
/// `[B_u, B_v, B_uu, B_uv, B_vv]`.
fn second<T: Trig>(base: &Surface, u: T, v: T) -> [[T; 3]; 5] {
    let [u, v] = D1::seed2(u, v);
    let b = base_eval::<D1<D1<T>>, Below>(base, u, v, [Approach::Above; 2]);
    let c = [b.x, b.y, b.z];
    [
        c.map(|x| x.v.du),
        c.map(|x| x.v.dv),
        c.map(|x| x.du.du),
        c.map(|x| x.du.dv),
        c.map(|x| x.dv.dv),
    ]
}

/// The fold check's quantities over `(u, v)`: `(W^2, Phi, Psi)` and the mean-curvature
/// numerator `E N' - 2 F M' + G L'` with `L' N' - M'^2` (module docs).
struct Shape<T> {
    w2: T,
    phi: T,
    psi: T,
    mean: T,
    gauss: T,
}

fn shape<T: Trig>(base: &Surface, d: f64, u: T, v: T) -> Shape<T> {
    shape_of(second(base, u, v), d)
}

/// [`shape`] on a pole's band, from its factor ([`pole::shape`]): the quantities divided by
/// their powers of `λ`, which keep their signs.
fn pole_shape<T: Trig>(pole: &PoleFactor, d: f64, u: T, v: T) -> Shape<T> {
    let [uu, vv] = D1::seed2(u, v);
    let c = pole.factor().point_over([uu, vv], [Approach::Above; 2]);
    let j = [
        c.map(|x| x.v.v),
        c.map(|x| x.v.du),
        c.map(|x| x.v.dv),
        c.map(|x| x.du.du),
        c.map(|x| x.du.dv),
        c.map(|x| x.dv.dv),
    ];
    let l = pole.lambda(match pole.across() {
        ParamAxis::U => u,
        ParamAxis::V => v,
    });
    pole::shape(pole, j, l, d)
}

/// [`pole_shape`] over the box `u x v` with its slopes, from the factor's centred form;
/// `None` where that is not enclosed.
fn pole_shape_over(pole: &PoleFactor, d: f64, u: Ivl, v: Ivl) -> Option<Shape<D1<Ivl>>> {
    let j = nurbs_partials::<3>(pole.factor(), u, v, [false, false])?;
    let at = |i, k, c: usize| {
        j.get(i, k)
            .and_then(|x| x.get(c).copied())
            .unwrap_or_else(Ivl::whole)
    };
    let p = |i, k| {
        [0, 1, 2].map(|c| D1 {
            v: at(i, k, c),
            du: at(i + 1, k, c),
            dv: at(i, k + 1, c),
        })
    };
    let l = pole.lambda(match pole.across() {
        ParamAxis::U => D1::u(u),
        ParamAxis::V => D1::v(v),
    });
    Some(pole::shape(
        pole,
        [p(0, 0), p(1, 0), p(0, 1), p(2, 0), p(1, 1), p(0, 2)],
        l,
        d,
    ))
}

/// [`shape`] over the box `u x v` with its slopes, the base's partials from its net's
/// centred form where it is a net ([`net_partials`]), else read in a dual of a dual of a
/// dual.
fn shape_over(base: &Surface, d: f64, u: Ivl, v: Ivl) -> Shape<D1<Ivl>> {
    let Some(j) = net_partials::<3>(base, u, v, [false, false]) else {
        return shape(base, d, D1::u(u), D1::v(v));
    };
    let at = |i, k, c: usize| {
        j.get(i, k)
            .and_then(|x| x.get(c).copied())
            .unwrap_or_else(Ivl::whole)
    };
    let p = |i, k| {
        [0, 1, 2].map(|c| D1 {
            v: at(i, k, c),
            du: at(i + 1, k, c),
            dv: at(i, k + 1, c),
        })
    };
    shape_of([p(1, 0), p(0, 1), p(2, 0), p(1, 1), p(0, 2)], d)
}

/// The base's partials to total order `N` over the box `u x v` of the offset's uv (each
/// flipped direction negated, and its odd partials with it), where the base is a net: the
/// net's centred Taylor form about the box's middle, cut at its knots
/// ([`NurbsSurface::partials_over`]). Its width shrinks with the box's; the net's formulas
/// run on intervals (de Boor's recurrence, the rational quotient) widen by the degree at
/// every step, past any use over a box a hundredth of the domain wide (research 80, the PK2
/// fix). `None` for
/// any other base, a box outside the net's domain, or a weight not proved positive: the
/// caller reads the base by its formulas.
fn net_partials<const N: usize>(
    base: &Surface,
    u: Ivl,
    v: Ivl,
    [fu, fv]: [bool; 2],
) -> Option<SurfaceJet<[Ivl; 3], N>> {
    nurbs_partials(base.exact_net()?, u, v, [fu, fv])
}

/// [`net_partials`] of a net.
fn nurbs_partials<const N: usize>(
    net: &NurbsSurface<3>,
    u: Ivl,
    v: Ivl,
    [fu, fv]: [bool; 2],
) -> Option<SurfaceJet<[Ivl; 3], N>> {
    let bu = if fu { -u } else { u };
    let bv = if fv { -v } else { v };
    let j = net.partials_over::<N>([bu, bv], 0, About::Middle).ok()?;
    Some(SurfaceJet::from_fn(|i, k| {
        let x = j.get(i, k).unwrap_or([Ivl::whole(); 3]);
        if (fu && i % 2 == 1) ^ (fv && k % 2 == 1) {
            x.map(|c| -c)
        } else {
            x
        }
    }))
}

/// The fold check's quantities from the base's partials `[B_u, B_v, B_uu, B_uv, B_vv]`.
fn shape_of<T: Trig>([bu, bv, buu, buv, bvv]: [[T; 3]; 5], d: f64) -> Shape<T> {
    let m = cross(bu, bv);
    let w2 = m[0].sqr() + m[1].sqr() + m[2].sqr();
    let w = w2.sqrt();
    let (e, f, g) = (dot(bu, bu), dot(bu, bv), dot(bv, bv));
    let (l, mm, n) = (dot(buu, m), dot(buv, m), dot(bvv, m));
    let two = T::lift(2.0);
    let mean = e * n - two * f * mm + g * l;
    let gauss = l * n - mm.sqr();
    let d = T::lift(d);
    Shape {
        w2,
        phi: w2.sqr() - d * w * mean + d.sqr() * gauss,
        psi: w2 * w - d * mean / two,
        mean,
        gauss,
    }
}

/// Positive over the piece, proved: the natural enclosure `f.v` or the centred one
/// `f(m) + f_u (u - u_m) + f_v (v - v_m)` (mean value theorem, the partials enclosed over
/// the piece) above zero. The centred form's width shrinks with the square of the piece's,
/// the natural form's only with its width, which the products in `Phi` widen many times.
fn above(f: D1<Ivl>, mid: Ivl, hu: Ivl, hv: Ivl) -> bool {
    f.v.lo > 0.0 || (mid + f.du * hu + f.dv * hv).lo > 0.0
}

/// Whether the offset of a net base is defined over the fit's box `over` past the box
/// `regular` the fold check proved (module docs, "The box past the face"; row PF3139): the
/// base's normal proved nonzero there ([`Surface::normal_unproved_in`]) but on a pole's band,
/// before the fit, so a certified fit is
/// never asked across a curve where the base has no normal. Its cells there would have no
/// finite enclosure at any size, each fit halving them again (SolidCraft's form wall shelled
/// 6.825 mm in ran past 300 s where the fit would at last have refused as below).
///
/// # Errors
///
/// [`ProceduralError::Unbounded`] with the first piece where the normal is not proved, the
/// cause the fit would end with; the budget and the stop as [`ProceduralError::Fit`].
fn defined_past(
    base: &Surface,
    poles: &[PoleFactor],
    over: Extent2d,
    regular: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), ProceduralError> {
    let (c, e) = (regular.min(), regular.max());
    // The face's box is the fold check's; a pole's band has its factor's normal there
    // (`pole_at`, as the fit reads it), not the base's.
    let mut proved = |r: Extent2d| {
        let (a, b) = (r.min(), r.max());
        (c.x <= a.x && c.y <= a.y && b.x <= e.x && b.y <= e.y)
            || pole_at(
                poles,
                [Ivl::new(a.x, b.x), Ivl::new(a.y, b.y)],
                [Approach::Above; 2],
            )
            .is_some()
    };
    match base.normal_unproved_in(over, &mut proved, budget, stop) {
        Ok(None) => Ok(()),
        Ok(Some(cell)) => Err(ProceduralError::Unbounded { cell }),
        Err(SurfaceError::Exhausted(e)) => {
            Err(ProceduralError::Fit(ApproximateError::Exhausted(e)))
        }
        Err(SurfaceError::Stopped) => Err(ProceduralError::Fit(ApproximateError::Stopped(Stopped))),
        // No other refusal is made: the box is not proved defined.
        Err(_) => Err(ProceduralError::Unbounded { cell: over }),
    }
}

/// What the fold checks of [`Offset`] ask with: `base` [`opened`] over `regular`, its poles and
/// the distance in mm.
///
/// # Errors
///
/// [`ProceduralError::NotFinite`] for the distance, [`ApproximateError::Domain`] for a box that
/// is empty or not finite.
fn fold_asked(
    base: &Surface,
    distance: Length,
    regular: Extent2d,
) -> Result<(Surface, Poles, f64), ProceduralError> {
    let d = distance.mm();
    if !d.is_finite() {
        return Err(ProceduralError::NotFinite);
    }
    let (lo, hi) = (regular.min(), regular.max());
    let finite = [lo.x, lo.y, hi.x, hi.y].iter().all(|x| x.is_finite());
    if !(finite && lo.x < hi.x && lo.y < hi.y) {
        return Err(ProceduralError::Fit(ApproximateError::Domain));
    }
    let base = opened(base.clone(), &regular);
    let poles = poles_of(&base, &regular)?;
    Ok((base, poles, d))
}

/// The fold check over `over` (module docs): [`Fold::Clear`], [`Fold::Undecided`] past
/// `cap` pieces ([`MAX_FOLD_PIECES`] from [`Offset::new`]), or
/// [`ProceduralError::SelfIntersecting`] at a middle not shown clear ([`Middle::Doubted`]).
fn fold(
    base: &Surface,
    poles: &[PoleFactor],
    d: f64,
    (over, region): (Extent2d, &dyn FaceRegion),
    cap: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Fold, ProceduralError> {
    let asked = (cap, Middle::Doubted);
    match walk(base, poles, d, (over, region), asked, budget, stop)? {
        Walked::Clear => Ok(Fold::Clear),
        Walked::Undecided { at } => Ok(Fold::Undecided { at }),
        Walked::Folds { at, cuts: [cu, cv] } => {
            // The refusal names the point whose radius it names (the pin's #33871): the
            // fold's own point can bend far less tightly than the wall it names.
            let witness = (region, Some([at.x, at.y]));
            let (radius, named) = largest_wall(base, poles, d, (&cu, &cv), witness, stop)?
                .unwrap_or((f64::INFINITY, at));
            Err(ProceduralError::SelfIntersecting {
                at: if radius.is_finite() { named } else { at },
                radius,
                owed: Some(Owed::FoldWall),
            })
        }
    }
}

/// Which middles of [`walk`]'s pieces end it as a fold.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Middle {
    /// One not shown clear: a factor's enclosure there reaches zero.
    Doubted,
    /// One proved to fold: a factor's enclosure there lies at zero or below whole.
    Proved,
}

/// [`walk`]'s answer.
enum Walked {
    Clear,
    Undecided {
        at: Point2,
    },
    /// The middle that ended the walk, by its [`Middle`], and the box's cuts along u and v.
    Folds {
        at: Point2,
        cuts: [Vec<f64>; 2],
    },
}

/// The walk of the fold check over `over`, to `cap` pieces or a middle that `ends` it.
///
/// Over the face's part of the box only (`region`, the pin's `certify_regular_on`, #20961):
/// a piece is placed against the face only once it is neither cleared nor proved to fold at
/// its middle, so a face whose offset clears asks the region nothing; a piece proved off the
/// face is left out, a fold counts only at a middle proved on the face (its piece on the face
/// whole, or [`FaceRegion::contains`]), and a piece the region cannot place is split as any
/// undecided piece, so an unknown region only makes the test as strict as over the whole box.
/// The corners' normals are read only at the corners of pieces not proved off the face.
fn walk(
    base: &Surface,
    poles: &[PoleFactor],
    d: f64,
    (over, region): (Extent2d, &dyn FaceRegion),
    (cap, ends): (usize, Middle),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Walked, ProceduralError> {
    let cuts = |axis, lo: f64, hi: f64, ext| {
        let mut c = vec![lo];
        c.extend(breaks(base, axis, ext).ok_or(ProceduralError::Unbounded { cell: over })?);
        c.push(hi);
        Ok::<_, ProceduralError>(c)
    };
    if clear_by_polynomial(base, d, over)? {
        return Ok(Walked::Clear);
    }
    let (lo, hi) = (over.min(), over.max());
    let cu = cuts(ParamAxis::U, lo.x, hi.x, over.x_interval())?;
    let cv = cuts(ParamAxis::V, lo.y, hi.y, over.y_interval())?;
    // Each piece with whether it is proved on the face whole.
    let mut queue: VecDeque<([f64; 4], bool)> = VecDeque::new();
    // The pieces between the breaks proved off the face, by their (u, v) index.
    let mut off = vec![vec![false; cv.len().saturating_sub(1)]; cu.len().saturating_sub(1)];
    for (i, u) in cu.windows(2).enumerate() {
        for (j, v) in cv.windows(2).enumerate() {
            if let ([u0, u1], [v0, v1]) = (u, v) {
                let piece = [*u0, *u1, *v0, *v1];
                if region.is_whole() {
                    queue.push_back((piece, true));
                    continue;
                }
                match place_of(region, piece) {
                    Place::Outside => {
                        if let Some(o) = off.get_mut(i).and_then(|r| r.get_mut(j)) {
                            *o = true;
                        }
                    }
                    place => queue.push_back((piece, place == Place::Inside)),
                }
            }
        }
    }
    // Whether a corner of the cuts touches a piece not proved off the face.
    let touched = |i: usize, j: usize| {
        let near = |k: usize, len: usize| k.saturating_sub(1)..k.min(len.saturating_sub(1)) + 1;
        near(i, off.len()).any(|a| {
            near(j, off.first().map_or(0, Vec::len))
                .any(|b| off.get(a).and_then(|r| r.get(b)) == Some(&false))
        })
    };
    // A pole at a corner of the box or of a piece between breaks (a sphere's or a torus's
    // seam on its axis, a cone's apex): no normal, no offset, found before the pieces near
    // it are split to the cap.
    for (i, &u) in cu.iter().enumerate() {
        for (j, &v) in cv.iter().enumerate() {
            if !touched(i, j) {
                continue;
            }
            budget
                .charge(1)
                .map_err(|e| ProceduralError::Fit(ApproximateError::Exhausted(e)))?;
            let w2 = match pole_at(poles, [u, v], [Approach::Above; 2]) {
                Some(p) => pole_shape(p, d, u, v).w2,
                None => shape(base, d, u, v).w2,
            };
            if w2.is_nan() || w2 <= 0.0 {
                return Err(ProceduralError::NoNormal {
                    at: Point2::new(u, v),
                });
            }
        }
    }
    let mut pieces = 0_usize;
    while let Some(([u0, u1, v0, v1], inside)) = queue.pop_front() {
        stop.check()
            .map_err(|e| ProceduralError::Fit(ApproximateError::Stopped(e)))?;
        budget
            .charge(1)
            .map_err(|e| ProceduralError::Fit(ApproximateError::Exhausted(e)))?;
        pieces += 1;
        let (um, vm) = (u0 + (u1 - u0) / 2.0, v0 + (v1 - v0) / 2.0);
        let (at, cleared) = piece_shape(base, poles, d, [u0, u1, v0, v1]);
        if cleared {
            continue;
        }
        // Undecided here: where the piece lies against the face, read once.
        let mut placed = inside.then_some(Place::Inside);
        let mut place = || *placed.get_or_insert_with(|| place_of(region, [u0, u1, v0, v1]));
        if at.w2.hi.is_nan() || at.w2.hi <= 0.0 {
            if place() == Place::Outside {
                continue;
            }
            return Err(ProceduralError::NoNormal {
                at: Point2::new(um, vm),
            });
        }
        if at.w2.lo > 0.0 && !(at.phi.lo > 0.0 && at.psi.lo > 0.0) {
            let mid = Point2::new(um, vm);
            // `Phi` is the factors' product and `Psi` their sum, each times a positive form: one
            // of the two at zero or below puts a factor there.
            let folds = ends == Middle::Doubted || at.phi.hi <= 0.0 || at.psi.hi <= 0.0;
            let on_face = match place() {
                Place::Outside => continue,
                Place::Inside => true,
                Place::Unknown => folds && region.contains(mid),
            };
            if folds && on_face {
                return Ok(Walked::Folds {
                    at: mid,
                    cuts: [cu, cv],
                });
            }
            // A fold off the face says nothing of the face's offset, a middle in doubt nothing of
            // the piece's: split on.
            let inside = placed == Some(Place::Inside);
            if split(&mut queue, [u0, u1, v0, v1], inside, pieces, cap) {
                continue;
            }
            return Ok(Walked::Undecided { at: mid });
        }
        if !region.is_whole() && place() == Place::Outside {
            continue;
        }
        let room = um > u0 && um < u1 && vm > v0 && vm < v1;
        if pieces + queue.len() >= cap || !room {
            // The pin's test: `Phi`, `(1 - k1 d)(1 - k2 d)` times a positive form, in
            // Bernstein form over the whole box, its root bounded by a tangent
            // (`NurbsSurface::certify_offset_regular`). The enclosures above stop short
            // where the products in `Phi` widen past its size; the polynomial's
            // coefficients close on its values. `Phi > 0` on the box (connected) leaves
            // neither factor a zero there, so each keeps its sign; both are positive at
            // this piece's middle (`Phi` and `Psi`, their sum's form, above 0 there), so on
            // the whole box.
            if let Surface::Nurbs(n) = base
                && at.w2.lo > 0.0
                && at.phi.lo > 0.0
                && at.psi.lo > 0.0
                && n.certify_offset_regular(d, over)
                    .map_err(ProceduralError::Net)?
                    == Regularity::Regular
            {
                return Ok(Walked::Clear);
            }
            return Ok(Walked::Undecided {
                at: Point2::new(um, vm),
            });
        }
        split(
            &mut queue,
            [u0, u1, v0, v1],
            placed == Some(Place::Inside),
            pieces,
            usize::MAX,
        );
    }
    Ok(Walked::Clear)
}

/// The fold check's quantities at the middle of a piece between the base's breaks, and whether
/// `Phi` and `Psi` are proved above zero over the whole of it: both factors positive, no fold.
///
/// Along a side with no double strictly inside it (one a unit wide, or a point) the middle would
/// be an end of the piece, a break of the base perhaps, where a reading at the point is the next
/// piece's: its curvature may be another. That side is not centred: the middle is read over all
/// of it, by the piece's own enclosure, and the centred form is the mean value along the other
/// side alone (row PF7328).
fn piece_shape(
    base: &Surface,
    poles: &[PoleFactor],
    d: f64,
    [u0, u1, v0, v1]: [f64; 4],
) -> (Shape<Ivl>, bool) {
    let (bu, bv) = (Ivl::new(u0, u1), Ivl::new(v0, v1));
    // the middle, or the whole side, and how far the side lies from it
    let centred = |lo: f64, hi: f64| {
        let m = lo + (hi - lo) / 2.0;
        if lo < m && m < hi {
            (Ivl::from(m), Ivl::new(lo, hi) - Ivl::from(m), true)
        } else {
            (Ivl::new(lo, hi), Ivl::from(0.0), false)
        }
    };
    let ((mu, hu, in_u), (mv, hv, in_v)) = (centred(u0, u1), centred(v0, v1));
    let inside = in_u && in_v;
    let values = |s: Shape<D1<Ivl>>| Shape {
        w2: s.w2.v,
        phi: s.phi.v,
        psi: s.psi.v,
        mean: s.mean.v,
        gauss: s.gauss.v,
    };
    let of_pole = |p: &PoleFactor| {
        let s = pole_shape_over(p, d, bu, bv)?;
        let at = if inside {
            pole_shape(p, d, mu, mv)
        } else {
            values(pole_shape_over(p, d, mu, mv)?)
        };
        Some((at, s))
    };
    let pole = pole_at(poles, [bu, bv], [Approach::Above; 2]);
    let (at, s) = pole.and_then(of_pole).unwrap_or_else(|| {
        let at = if inside {
            shape(base, d, mu, mv)
        } else {
            values(shape_over(base, d, mu, mv))
        };
        (at, shape_over(base, d, bu, bv))
    });
    let clear = above(s.phi, at.phi, hu, hv) && above(s.psi, at.psi, hu, hv);
    (at, clear)
}

/// Whether `at` is one of the base's breaks along `axis`, or cannot be told not to be: its pieces
/// there may bend differently.
fn on_break(base: &Surface, axis: ParamAxis, at: f64) -> bool {
    Extent1d::new(at.next_down(), at.next_up())
        .is_none_or(|b| breaks(base, axis, b).is_none_or(|k| !k.is_empty()))
}

/// Whether a side of `over` is one point on an end of `regular`, inside `within`, that is a
/// break of the base: a fold check over `regular` looked at one of the two pieces that meet
/// there, and the point is on both (row PF7328).
fn one_sided(base: &Surface, over: Extent2d, regular: Extent2d, within: Extent2d) -> bool {
    let along = |axis, over: Extent1d, regular: Extent1d, within: Extent1d| {
        let t = over.min();
        t == over.max()
            && (t == regular.min() || t == regular.max())
            && within.min() < t
            && t < within.max()
            && on_break(base, axis, t)
    };
    along(
        ParamAxis::U,
        over.x_interval(),
        regular.x_interval(),
        within.x_interval(),
    ) || along(
        ParamAxis::V,
        over.y_interval(),
        regular.y_interval(),
        within.y_interval(),
    )
}

/// Whether `base` moved by `d` is proved not to fold over the whole of `over`, a box in
/// `within`, by one test of each piece between the base's breaks ([`piece_shape`]), none halved.
///
/// A side of `over` that is one point on a break is read as the unit either side of it, inside
/// `within`: the base's two pieces there may bend differently, and both hold the point.
fn unfolded(
    base: &Surface,
    poles: &[PoleFactor],
    d: f64,
    over: Extent2d,
    within: Extent2d,
) -> bool {
    let cuts = |axis, over: Extent1d, within: Extent1d| {
        let (lo, hi) = (over.min(), over.max());
        if lo == hi && on_break(base, axis, lo) {
            let mut c = vec![
                lo.next_down().max(within.min()),
                lo,
                hi.next_up().min(within.max()),
            ];
            c.dedup();
            return Some(c);
        }
        let mut c = vec![lo];
        c.extend(breaks(base, axis, over)?);
        c.push(hi);
        Some(c)
    };
    let (Some(cu), Some(cv)) = (
        cuts(ParamAxis::U, over.x_interval(), within.x_interval()),
        cuts(ParamAxis::V, over.y_interval(), within.y_interval()),
    ) else {
        return false;
    };
    cu.windows(2).all(|u| {
        cv.windows(2).all(|v| match (u, v) {
            (&[u0, u1], &[v0, v1]) => piece_shape(base, poles, d, [u0, u1, v0, v1]).1,
            _ => false,
        })
    })
}

/// Whether a net base's offset by `d` is proved clear over the whole of `over` by the pin's
/// test (module docs, "A net base is asked the pin's test first"): `Phi > 0` on every patch
/// ([`NurbsSurface::certify_offset_regular`]) and both `Phi` and `Psi` above zero at the
/// box's middle. `false` for any other base, a box not inside the net's domain, and wherever
/// that is not proved.
fn clear_by_polynomial(base: &Surface, d: f64, over: Extent2d) -> Result<bool, ProceduralError> {
    let Surface::Nurbs(n) = base else {
        return Ok(false);
    };
    // A box past the net's domain (a fit's box grown past the face, a periodic copy) is not
    // its patches: the enclosures read it.
    let (dom, lo, hi) = (n.domain(), over.min(), over.max());
    if !(dom.min().x <= lo.x && dom.min().y <= lo.y && hi.x <= dom.max().x && hi.y <= dom.max().y) {
        return Ok(false);
    }
    let mid = over.mid();
    let at = shape(base, d, Ivl::from(mid.x), Ivl::from(mid.y));
    if !(at.w2.lo > 0.0 && at.phi.lo > 0.0 && at.psi.lo > 0.0) {
        return Ok(false);
    }
    Ok(n.certify_offset_regular(d, over)
        .map_err(ProceduralError::Net)?
        == Regularity::Regular)
}

/// Where the piece `[u0, u1, v0, v1]` lies against `region` (unknown for a box that is not
/// one).
fn place_of(region: &dyn FaceRegion, [u0, u1, v0, v1]: [f64; 4]) -> Place {
    Extent2d::from_bounds(u0, v0, u1, v1).map_or(Place::Unknown, |b| region.place(b))
}

/// Halves `piece` across its longer side onto `queue`, its halves on the face whole where it
/// is (`inside`); `false` (nothing pushed) where `pieces` and the queue reach `cap` or the
/// piece has no room left to halve.
fn split(
    queue: &mut VecDeque<([f64; 4], bool)>,
    [u0, u1, v0, v1]: [f64; 4],
    inside: bool,
    pieces: usize,
    cap: usize,
) -> bool {
    let (um, vm) = (u0 + (u1 - u0) / 2.0, v0 + (v1 - v0) / 2.0);
    let room = um > u0 && um < u1 && vm > v0 && vm < v1;
    if pieces + queue.len() >= cap || !room {
        return false;
    }
    if u1 - u0 >= v1 - v0 {
        queue.push_back(([u0, um, v0, v1], inside));
        queue.push_back(([um, u1, v0, v1], inside));
    } else {
        queue.push_back(([u0, u1, v0, vm], inside));
        queue.push_back(([u0, u1, vm, v1], inside));
    }
    true
}

/// The radius `1 / k` of the largest principal curvature `k` on the offset's side (the sign
/// of `d`) at `(u, v)`, on `pole`'s factor where one holds there; infinite where the surface
/// bends away or its normal vanishes (the pin's `Derivatives::wall`, `sheets.rs`).
fn wall(base: &Surface, pole: Option<&PoleFactor>, d: f64, u: f64, v: f64) -> f64 {
    let s = pole.map_or_else(|| shape(base, d, u, v), |p| pole_shape(p, d, u, v));
    if !(s.w2 > 0.0 && s.w2.is_finite()) {
        return f64::INFINITY;
    }
    let w = s.w2.sqrt();
    let h = s.mean / (2.0 * s.w2 * w);
    let g = s.gauss / s.w2.sqr();
    let r = (h * h - g).max(0.0).sqrt();
    let k = if d >= 0.0 { h + r } else { r - h };
    if k > 0.0 { 1.0 / k } else { f64::INFINITY }
}

/// The samples per side of a piece [`largest_wall`] reads: `0, 1/8, .., 1` (the pin's 9 x 9).
const WALL_SAMPLES: u8 = 8;

/// The steps of [`descend`]'s pattern search (the pin's 60), from a sixteenth of the piece.
const DESCEND_STEPS: usize = 60;

/// The least radius [`largest_wall`] has read: its piece with whether that lies on the face whole, and
/// the local point.
type Least = (f64, ([f64; 4], bool), f64, f64);

/// The largest wall a fold at `fold` leaves, named in its refusal: the least radius of
/// curvature on the offset's side over the pieces `cuts` (the box cut at the base's breaks),
/// read on a 9 x 9 grid per piece and then by a pattern search from the least sample
/// ([`descend`]); where that is not below `|d|` (a bend that tightens to nothing between the
/// samples), also the search from the fold's own point, whose radius is. The pin's
/// `largest_wall_among`, `descend` and `wall_from` (`offset/construction/sheets.rs`, #26282).
///
/// Over the face's part of the box only (`region`, the pin's `largest_wall_on`, #20961): the
/// pieces proved off the face are left out, and a sample or a search step counts only at a
/// point on the face (its piece on the face whole, or [`FaceRegion::contains`]).
///
/// Sampled, as the pin's: the refusal is proved (the fold at `fold`), the room it names is
/// the least radius the search reached, not a certified minimum
/// (the refusal carries `Owed::FoldWall`).
///
/// `fold` is a point the fold is proved at, on the face. Without one the samples on the face are all
/// there is to search from, and the answer is `None` where none of them bends that way.
///
/// Returns the radius and the parameter point where the search reached it, the point the
/// refusal names (the pin's `LeastWall` of `least_wall_at`, #33871).
///
/// # Errors
///
/// The stop's, asked before each placement, each row of samples and each step of a search.
// perf: refusal path only, 81 shape readings per piece plus up to 480 for the two searches.
fn largest_wall(
    base: &Surface,
    poles: &[PoleFactor],
    d: f64,
    (cu, cv): (&[f64], &[f64]),
    (region, fold): (&dyn FaceRegion, Option<[f64; 2]>),
    stop: &Stop,
) -> Result<Option<(f64, Point2)>, ProceduralError> {
    let halted = |e| ProceduralError::Fit(ApproximateError::Stopped(e));
    // Each piece with whether it lies on the face whole; those proved off it left out.
    let mut placed: Vec<([f64; 4], bool)> = Vec::new();
    for u in cu.windows(2) {
        for v in cv.windows(2) {
            let ([u0, u1], [v0, v1]) = (u, v) else {
                continue;
            };
            stop.check().map_err(halted)?;
            let piece = [*u0, *u1, *v0, *v1];
            match place_of(region, piece) {
                Place::Outside => {}
                place => placed.push((piece, place == Place::Inside)),
            }
        }
    }
    // The radius at `(u, v)` of a piece, infinite off the face.
    let on_face = |inside: bool, u: f64, v: f64, r: f64| {
        if inside || region.contains(Point2::new(u, v)) {
            r
        } else {
            f64::INFINITY
        }
    };
    let pole_of = |[u0, u1, v0, v1]: [f64; 4]| {
        pole_at(
            poles,
            [Ivl::new(u0, u1), Ivl::new(v0, v1)],
            [Approach::Above; 2],
        )
    };
    // The least radius so far: its piece, whether that lies on the face whole, and the local point.
    let mut best: Option<Least> = None;
    for &(piece, inside) in &placed {
        let pole = pole_of(piece);
        let [u0, u1, v0, v1] = piece;
        let mut here = (f64::INFINITY, 0.5, 0.5);
        for a in 0..=WALL_SAMPLES {
            stop.check().map_err(halted)?;
            for c in 0..=WALL_SAMPLES {
                let (s, t) = (
                    f64::from(a) / f64::from(WALL_SAMPLES),
                    f64::from(c) / f64::from(WALL_SAMPLES),
                );
                let (u, v) = (u0 + s * (u1 - u0), v0 + t * (v1 - v0));
                let r = wall(base, pole, d, u, v);
                if r < here.0 && on_face(inside, u, v, r).is_finite() {
                    here = (r, s, t);
                }
            }
        }
        if best.is_none_or(|b| here.0 < b.0) {
            best = Some((here.0, (piece, inside), here.1, here.2));
        }
    }
    // The piece holding `fold`, with the fold's local point there.
    let from_fold = || {
        let [u, v] = fold?;
        placed
            .iter()
            .find(|&&([u0, u1, v0, v1], _)| {
                u0 < u1 && v0 < v1 && (u0..=u1).contains(&u) && (v0..=v1).contains(&v)
            })
            .map(|&(piece, inside)| {
                let [u0, u1, v0, v1] = piece;
                let (s, t) = ((u - u0) / (u1 - u0), (v - v0) / (v1 - v0));
                let r = wall(base, pole_of(piece), d, u, v);
                (r, (piece, inside), s, t)
            })
    };
    // No sample bends that way: the search starts from the fold, a point that does.
    if best.is_none_or(|b| !b.0.is_finite()) {
        best = from_fold();
    }
    let search = |start: Option<Least>| {
        let Some((r, (piece, inside), s, t)) = start else {
            return Ok(None);
        };
        let [u0, u1, v0, v1] = piece;
        let (r, s, t) = descend(
            |s, t| {
                let (u, v) = (u0 + s * (u1 - u0), v0 + t * (v1 - v0));
                on_face(inside, u, v, wall(base, pole_of(piece), d, u, v))
            },
            (r, s, t),
            stop,
        )
        .map_err(halted)?;
        let at = Point2::new(u0 + s * (u1 - u0), v0 + t * (v1 - v0));
        Ok(Some((r, at)))
    };
    let found = search(best)?;
    if found.is_some_and(|f| f.0 < d.abs()) {
        return Ok(found);
    }
    let from_fold = search(from_fold())?;
    Ok(match (found, from_fold) {
        (Some(a), Some(b)) if b.0 < a.0 => Some(b),
        (None, b) => b,
        (a, _) => a,
    })
}

/// The pattern search of [`largest_wall`] in one piece, its local `(s, t)` in `[0, 1]`, from
/// the radius `r` at `(s, t)`: steps of a sixteenth along each local axis, halved where none
/// lowers `wall`, [`DESCEND_STEPS`] times; the least radius reached and the local point where
/// it was reached (the pin's `descend`).
fn descend(
    wall: impl Fn(f64, f64) -> f64,
    (mut r, mut s, mut t): (f64, f64, f64),
    stop: &Stop,
) -> Result<(f64, f64, f64), Stopped> {
    let mut step = 1.0 / 16.0;
    for _ in 0..DESCEND_STEPS {
        stop.check()?;
        let mut moved = false;
        for (ds, dt) in [(step, 0.0), (-step, 0.0), (0.0, step), (0.0, -step)] {
            let (s2, t2) = ((s + ds).clamp(0.0, 1.0), (t + dt).clamp(0.0, 1.0));
            let r2 = wall(s2, t2);
            if r2 < r {
                (r, s, t, moved) = (r2, s2, t2, true);
            }
        }
        if !moved {
            step *= 0.5;
        }
    }
    Ok((r, s, t))
}

/// The knots of a NURBS base inside `over` across which its offset is not twice
/// differentiable (its joints, first), and of those the ones across which it is not
/// differentiable at all (its kinks, second): the normal takes one derivative more, so those
/// where a partial of the base of order up to 3 steps ([`NurbsSurface::steps`]), and of those
/// up to 2.
///
/// The pin's `offset_knots` (`offset/construction/sheets.rs`) takes a break `3 - min(c, 2)`
/// times, `c` the normal's continuity there: twice where the base is twice differentiable
/// (`c = 1`), three times, the net then only continuous, where it is once (`c = 0`: a knot of
/// multiplicity `p - 1`, or a continued side's ruled span, whose second partial steps).
///
/// The multiplicity only says that one may. A base continued past its ends
/// ([`crate::extend::extend`]) has a knot of its degree's multiplicity at each old end and one
/// polynomial on both sides, and a net cut there has more knots than its shape needs.
///
/// A joint only places the net's knots. The fit's cells are cut at every knot of the base
/// ([`SurfaceFn::breaks`]) and bounded on each piece's own polynomial, so a step too small to
/// be told from rounding, and taken for none, is inside the bound as any other error is. So is
/// a joint within rounding of an end of `over`: a face's box is an enclosure, which passes the
/// joint the face ends at by a few units, and no span fits between the two.
///
/// On another copy of a closed base, the copy's inner knots are its joints, each read on the
/// net's own knot (PF826). The place one copy meets the next is read there as the domain's
/// end, where no step is read (as on the net's own copy); the fit's cells are cut there
/// ([`breaks`]), so the bound holds across it. `None` where the lines cannot be told.
fn joints(base: &Surface, axis: ParamAxis, over: Extent1d) -> Option<(Vec<f64>, Vec<f64>)> {
    let Surface::Nurbs(n) = base else {
        return Some((Vec::new(), Vec::new()));
    };
    let k = n.knot_vector(axis);
    let near = EPS_REL * (1.0 + over.min().abs().max(over.max().abs()));
    let mut joints = Vec::new();
    let mut kinks = Vec::new();
    for l in n.knot_lines(axis, over.min() + near, over.max() - near)? {
        if !(k.degree() < l.times + 3 && n.steps::<3>(axis, l.own).unwrap_or(true)) {
            continue;
        }
        joints.push(l.at);
        if n.steps::<2>(axis, l.own).unwrap_or(true) {
            kinks.push(l.at);
        }
    }
    Some((joints, kinks))
}

/// Of the kinks `[u, v]` of the offset of `base`, those its net is fitted level across
/// ([`SurfaceFn::level_kinks`]; row PF12341), in the directions `seams` the net is closed in: the
/// base's curvature is not seen to step there ([`NurbsSurface::level_lines`]). At an ellipse's axes
/// the second partial steps along the wall alone, and the offset keeps its first partial; the
/// net, only continuous there, turned by its fit's error. Asked where the net is closed, over the
/// base's whole turn, so a kink's place is its knot's own.
///
/// It chooses the fit and proves nothing: a step the reading misses leaves a net farther from
/// the offset, which the fit's own measure then sees as it sees any other.
fn level_kinks(
    base: &Surface,
    kinks: &[Vec<f64>; 2],
    seams: [bool; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[Vec<f64>; 2], ApproximateError> {
    let mut level = [Vec::new(), Vec::new()];
    let Surface::Nurbs(n) = base else {
        return Ok(level);
    };
    let axes = [ParamAxis::U, ParamAxis::V].into_iter().zip(seams);
    for (slot, ((axis, closes), kinks)) in level.iter_mut().zip(axes.zip(kinks)) {
        if closes {
            *slot = n.level_lines(axis, kinks, &mut |work| {
                stop.check()?;
                budget.charge(work).map_err(ApproximateError::from)
            })?;
        }
    }
    Ok(level)
}

/// How closely, against the offset distance, a runaway fit is fitted at the coarsest
/// ([`fit_floor`]): the pin's `OFFSET_FIT_RELATIVE` (`offset_executive/p1.rs`, #33805).
pub const OFFSET_FIT_RELATIVE: f64 = 1e-4;

/// The most, in body tolerances, [`fit_floor`] fits a runaway net to: the pin's
/// `OFFSET_FIT_MOST_BODY_TOLERANCES` (#33805), well inside the check's limit on an edge's
/// tolerance against the body's.
pub const OFFSET_FIT_MOST_BODY_TOLERANCES: f64 = 250.0;

/// The coarsest aim an operation on a body of tolerance `zone` lets an offset by `distance`
/// asked within `aim` be fitted again at where its fit at `aim` runs away (the pin's
/// `offset_fit_tolerance`, #33805): `aim`, but never finer than [`OFFSET_FIT_RELATIVE`] of
/// the distance, up to [`OFFSET_FIT_MOST_BODY_TOLERANCES`] body tolerances. Only an operation
/// that opts in passes it as the ceiling of [`Offset::regular_within`]; an explicit ask keeps
/// its aim (the pin's `certified_offset_surface` passes its tolerance twice).
#[must_use]
pub fn fit_floor(aim: f64, distance: f64, zone: f64) -> f64 {
    let floor = (OFFSET_FIT_RELATIVE * distance.abs()).min(OFFSET_FIT_MOST_BODY_TOLERANCES * zone);
    if floor.is_finite() && floor > aim {
        floor
    } else {
        aim
    }
}

/// The largest wall, the diagonal of its box over the body's tolerance, whose fit with a coarser
/// aim to fall back on is held to its own aim up to the cap ([`GiveUp::AtCap`]): 400 mm at the
/// default 1e-5, 40 mm at 1e-6, 4 mm at 1e-7. The fit of a larger one is given up at the pin's knot
/// budget ([`GiveUp::AtKnots`]), so the wall may stand off by up to [`OFFSET_FIT_RELATIVE`] of its
/// distance, which its face states.
///
/// A stopgap, measured and not derived (PF10044): the search for crossings between the faces ends
/// at its ceiling on large bodies, and a shell that builds on the coarser wall is then refused on
/// the finer one: from 6.5e7 on for a pipe that swells and narrows, and none up to 4.8e7. It
/// scales: a pipe at 1e-6 and one ten times larger at 1e-5 answer alike. It goes when that search
/// finishes there (PF10227).
pub const FINE_FIT_LARGEST: f64 = 4e7;

/// The coarser aim an operation allows an offset's fit, and when the fit at its own aim is given
/// up for it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Coarser {
    aim: f64,
    give_up: GiveUp,
}

impl Coarser {
    /// No coarser fit than `aim`, the fit's own.
    #[must_use]
    pub const fn none(aim: f64) -> Self {
        Self {
            aim,
            give_up: GiveUp::AtCap,
        }
    }

    /// What an operation on a body of tolerance `zone` allows an offset by `distance` asked within
    /// `aim`: [`fit_floor`], where the fit at `aim` would pass its cap, or for a wall of `size` (its
    /// box's diagonal) past [`FINE_FIT_LARGEST`] tolerances where it passes the pin's knot budget.
    /// Decided from these alone, before any fit.
    #[must_use]
    pub fn allowed(aim: f64, distance: f64, (size, zone): (f64, f64)) -> Self {
        Self {
            aim: fit_floor(aim, distance, zone),
            give_up: if size <= FINE_FIT_LARGEST * zone {
                GiveUp::AtCap
            } else {
                GiveUp::AtKnots
            },
        }
    }

    /// The coarser aim, the fit's own for [`Coarser::none`].
    #[must_use]
    pub const fn aim(self) -> f64 {
        self.aim
    }
}

/// The net of `source` within `aimed`, and the aim it is within: under [`Proofs::Defer`] and
/// [`Proofs::Sample`] by the pin's sampled rule ([`approximate_deferred`], the pin's
/// `sampled_offset_within`), else certified ([`Source::fit`], `certified_offset_within`).
/// Where `coarser` allows a coarser aim, a fit at the aim that is given up
/// ([`approximate_budgeted`], when: [`Coarser::allowed`]) is fitted again from the start at it.
/// That second fit is the pin's own (#33805), a declared retry (`Owed::PinRetry`, RD row of
/// PF5835); a fit had within the aim is the one asked for alone, bit for bit.
///
/// A search can also end at its cap ([`Ended::Cap`]) before it is given up: a source of many
/// spans has more knots to spend than the cap holds. Its last fit is past the aim, but is taken
/// where it is within the coarser one ([`had_within`]), which is then the aim it is within, as a
/// refit's is; else the source is fitted again as above.
fn fit_within(
    source: &Source<'_>,
    aimed: SurfaceAim,
    coarser: Coarser,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Approximation<3>, f64), ApproximateError> {
    let sampled = proofs.defers();
    let whole = |aimed: &SurfaceAim, budget: &mut Budget| {
        if sampled {
            approximate_deferred(source, aimed, budget, stop)
        } else {
            source.fit(aimed, budget, stop)
        }
    };
    if coarser.aim <= aimed.within {
        return whole(&aimed, budget).map(|fit| (fit, aimed.within));
    }
    let first = if sampled {
        approximate_budgeted(source, &aimed, (true, coarser.give_up), budget, stop)?
    } else {
        source.fit_budgeted(&aimed, coarser.give_up, budget, stop)?
    };
    match first {
        Some(fit) if fit.ended != Ended::Cap => return Ok((fit, aimed.within)),
        Some(fit) if had_within(&fit, coarser.aim, sampled, budget, stop)? => {
            let ended = Ended::Within;
            return Ok((Approximation { ended, ..fit }, coarser.aim));
        }
        _ => {}
    }
    // the pin's retry (`sampled_offset_within` / `certified_offset_within`): Owed::PinRetry
    // (the caller owes it where the net is a face's: `scx_offset::surface::refit_coarse`)
    // perf: the work of the fit given up is spent before the refit (the pin's cost too)
    let coarse = SurfaceAim {
        within: coarser.aim,
        ..aimed
    };
    whole(&coarse, budget).map(|fit| (fit, coarser.aim))
}

/// Whether `fit`, whose search ended short of its own aim, is within `aim`: every cell of it, and
/// each by a proof unless the fit is `sampled`. An unproven bound within it proves nothing. The
/// cells are paid for before they are read, one unit each.
fn had_within(
    fit: &Approximation<3>,
    aim: f64,
    sampled: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, ApproximateError> {
    stop.check()?;
    budget.charge(fit.cells.len() as u64)?;
    Ok(fit
        .cells
        .iter()
        .all(|c| c.bound.value() <= aim && (sampled || c.bound.is_certified())))
}

/// `bound` and `apart`, two certified distances, added and rounded up (`bound` as it is for 0).
fn outward(bound: f64, apart: f64) -> f64 {
    if apart > 0.0 {
        scx_num::interval::round_up(bound + apart)
    } else {
        bound
    }
}

/// The definition over the box, for [`approximate`].
struct Source<'a> {
    def: Def<'a>,
    over: Extent2d,
    breaks: [Vec<f64>; 2],
    joints: [Vec<f64>; 2],
    kinks: [Vec<f64>; 2],
    /// The kinks the net is fitted level across ([`level_kinks`]): none but where a face's net
    /// is fitted.
    level: [Vec<f64>; 2],
    /// Where the fit closes its net across a seam ([`SurfaceFn::seams`]).
    seams: [bool; 2],
    /// The base's patches, for [`SurfaceFn::eval_f64`], made on its first call.
    patches: std::sync::OnceLock<Option<fast::Patches>>,
}

impl<'a> Source<'a> {
    /// The base's patches where the base is a net read as it is (no pole, flip or placing),
    /// as the pin's sampled fit reads it (`fast`), made on the first call.
    fn patches(&self) -> Option<&fast::Patches> {
        self.patches
            .get_or_init(|| {
                let d = &self.def;
                let plain =
                    d.poles.is_empty() && d.flip == [false, false] && *d.place == Affine::IDENTITY;
                match d.base {
                    Surface::Nurbs(n) if plain => fast::Patches::of(n),
                    _ => None,
                }
            })
            .as_ref()
    }

    /// The base's point moved by the distance along its unit normal, from the point and the
    /// unnormalised normal; `None` where the normal vanishes.
    fn moved(&self, ([x, y, z], [a, b, c]): ([f64; 3], [f64; 3])) -> Option<[f64; 3]> {
        let len = (a * a + b * b + c * c).sqrt();
        if !(len > 0.0 && len.is_finite()) {
            return None;
        }
        let d = self.def.distance;
        let n = |m: f64| (m / len).clamp(-1.0, 1.0);
        Some([x + d * n(a), y + d * n(b), z + d * n(c)])
    }

    /// The definition over `over`, a box of the surface's uv: the base's breaks, joints and
    /// kinks inside it, read through the flips.
    ///
    /// # Errors
    ///
    /// [`ApproximateError::Domain`] where the breaks there cannot be told.
    fn new(def: Def<'a>, over: Extent2d) -> Result<Self, ApproximateError> {
        let cuts = |axis, along, flip| {
            let mut kinks = None;
            // perf: both lists from one reading of the net's steps
            let joints = through_flip(along, flip, |o| {
                let (joints, at) = joints(def.base, axis, o)?;
                kinks = Some(at);
                Some(joints)
            })?;
            Some((
                through_flip(along, flip, |o| breaks(def.base, axis, o))?,
                joints,
                through_flip(along, flip, |_| kinks)?,
            ))
        };
        let [fu, fv] = def.flip;
        let (bu, ju, ku) =
            cuts(ParamAxis::U, over.x_interval(), fu).ok_or(ApproximateError::Domain)?;
        let (bv, jv, kv) =
            cuts(ParamAxis::V, over.y_interval(), fv).ok_or(ApproximateError::Domain)?;
        Ok(Self {
            def,
            over,
            breaks: [bu, bv],
            joints: [ju, jv],
            kinks: [ku, kv],
            level: [Vec::new(), Vec::new()],
            seams: [false; 2],
            patches: std::sync::OnceLock::new(),
        })
    }

    /// The definition over `over` to be enclosed on, not fitted: the base's breaks alone, which
    /// are all [`crate::approximate::jet_of`] reads. `None` where they cannot be told.
    // perf: telling which breaks are joints and kinks reads the net's steps across every one
    // of them, which cost hundreds of times the enclosure they were not used for (row PF9436).
    fn enclosing(def: Def<'a>, over: Extent2d) -> Option<Self> {
        let [fu, fv] = def.flip;
        let cuts = |axis, along, flip| through_flip(along, flip, |o| breaks(def.base, axis, o));
        let breaks = [
            cuts(ParamAxis::U, over.x_interval(), fu)?,
            cuts(ParamAxis::V, over.y_interval(), fv)?,
        ];
        Some(Self {
            def,
            over,
            breaks,
            joints: [Vec::new(), Vec::new()],
            kinks: [Vec::new(), Vec::new()],
            level: [Vec::new(), Vec::new()],
            seams: [false; 2],
            patches: std::sync::OnceLock::new(),
        })
    }

    /// Whether the error forms bound this source ([`forms::applies`], and no sliver: a break
    /// of the base closer to an end of the box than [`forms::SLIVER`] of its width, as a
    /// face's that passes a knot by its rounding, leaves a piece whose forms are all
    /// rounding, which no halving narrows).
    fn by_forms(&self) -> bool {
        let clear = |cuts: &[f64], lo: f64, hi: f64| {
            let near = forms::SLIVER * (hi - lo);
            cuts.iter().all(|&b| {
                let gap = (b - lo).min(hi - b);
                gap <= 0.0 || gap >= near
            })
        };
        let [bu, bv] = &self.breaks;
        forms::applies(&self.def, self.over)
            && clear(bu, self.over.x_min(), self.over.x_max())
            && clear(bv, self.over.y_min(), self.over.y_max())
    }

    /// The fit within `aim`: certified by the error forms where they apply
    /// ([`forms::applies`], decided from the geometry, PF2628), else by the interval
    /// measure. One search either way.
    fn fit(
        &self,
        aim: &SurfaceAim,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Approximation<3>, ApproximateError> {
        if self.by_forms() {
            approximate_by_pieces(self, aim, budget, stop)
        } else {
            approximate(self, aim, budget, stop)
        }
    }

    /// [`Source::fit`], given up as [`crate::approximate_budgeted`] is.
    fn fit_budgeted(
        &self,
        aim: &SurfaceAim,
        give_up: GiveUp,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Approximation<3>>, ApproximateError> {
        if self.by_forms() {
            approximate_by_pieces_budgeted(self, aim, give_up, budget, stop)
        } else {
            approximate_budgeted(self, aim, (false, give_up), budget, stop)
        }
    }

    /// [`net_bound`] of `net`, by the certificate [`Source::fit`] would accept it by (the
    /// error forms read a polynomial net only: a rational one keeps the interval measure). A
    /// net whose weights are all one number is bounded as its polynomial net and their distance
    /// apart ([`Source::polynomial`]). A point of that net past what the distance leaves of
    /// `within` proves nothing of `net`, whose own interval measure then says.
    fn bound(
        &self,
        net: &NurbsSurface<3>,
        within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<NetBound, ApproximateError> {
        if let Some((polynomial, apart, left)) = self.polynomial(net, within) {
            let got = net_bound_by_pieces(self, &polynomial, left, budget, stop)?;
            if apart <= 0.0 || !got.past {
                return Ok(NetBound {
                    bound: outward(got.bound, apart),
                    past: got.past,
                });
            }
        }
        net_bound(self, net, within, budget, stop)
    }

    /// The polynomial net the error forms bound `net` by, its certified distance from `net`
    /// ([`NurbsSurface::as_polynomial`]) and what that leaves of `within`, rounded down. `None`
    /// where the forms do not apply ([`Source::by_forms`]), the weights differ, or the distance
    /// leaves nothing: `net` is then bounded as the rational surface it is.
    fn polynomial<'n>(
        &self,
        net: &'n NurbsSurface<3>,
        within: f64,
    ) -> Option<(std::borrow::Cow<'n, NurbsSurface<3>>, f64, f64)> {
        let (polynomial, apart) = net.as_polynomial().filter(|_| self.by_forms())?;
        if apart <= 0.0 {
            return Some((polynomial, 0.0, within));
        }
        let left = scx_num::interval::round_down(within - apart);
        (left > 0.0).then_some((polynomial, apart, left))
    }
}

impl SurfaceFn<3> for Source<'_> {
    fn domain(&self) -> Extent2d {
        self.over
    }

    fn breaks(&self, axis: ParamAxis) -> &[f64] {
        let [u, v] = &self.breaks;
        match axis {
            ParamAxis::U => u,
            ParamAxis::V => v,
        }
    }

    fn joints(&self, axis: ParamAxis) -> &[f64] {
        let [u, v] = &self.joints;
        match axis {
            ParamAxis::U => u,
            ParamAxis::V => v,
        }
    }

    fn kinks(&self, axis: ParamAxis) -> &[f64] {
        let [u, v] = &self.kinks;
        match axis {
            ParamAxis::U => u,
            ParamAxis::V => v,
        }
    }

    fn level_kinks(&self, axis: ParamAxis) -> &[f64] {
        let [u, v] = &self.level;
        match axis {
            ParamAxis::U => u,
            ParamAxis::V => v,
        }
    }

    fn seams(&self) -> [bool; 2] {
        self.seams
    }

    fn eval<T: Trig>(&self, u: T, v: T) -> [T; 3] {
        let p = self.def.eval::<T, Below>(u, v, [Approach::Above; 2]);
        [p.x, p.y, p.z]
    }

    /// On the base's Bézier patches where the base is a net read as it is (no pole, flip or
    /// placing), as the pin's sampled fit reads it (`fast`); else [`Self::eval`].
    fn eval_f64(&self, u: f64, v: f64) -> [f64; 3] {
        self.patches()
            .and_then(|f| f.point_normal(u, v))
            .and_then(|pn| self.moved(pn))
            .unwrap_or_else(|| self.eval(u, v))
    }

    /// [`Self::eval_f64`] over the grid, each direction's Bernstein values once a parameter
    /// (row PF4513): the same values.
    fn eval_grid_f64(&self, us: &[f64], vs: &[f64], out: &mut Vec<[f64; 3]>) {
        out.clear();
        let Some(f) = self.patches() else {
            out.extend(
                us.iter()
                    .flat_map(|&u| vs.iter().map(move |&v| (u, v)))
                    .map(|(u, v)| self.eval(u, v)),
            );
            return;
        };
        let at = us.iter().flat_map(|&u| vs.iter().map(move |&v| (u, v)));
        for ((u, v), pn) in at.zip(f.grid_point_normals(us, vs)) {
            out.push(
                pn.and_then(|pn| self.moved(pn))
                    .unwrap_or_else(|| self.eval(u, v)),
            );
        }
    }

    fn partials_over(&self, u: Ivl, v: Ivl) -> SurfaceJet<[Ivl; 3], 3> {
        BoxJet::partials(&self.def.jet::<4, 5, 4>(u, v))
    }

    fn partials_at(&self, u: f64, v: f64) -> SurfaceJet<[Ivl; 3], 2> {
        BoxJet::partials(&self.def.jet::<4, 4, 3>(Ivl::from(u), Ivl::from(v)))
    }

    /// A net's alone, whose own partials over a box are tight to every order. Without them
    /// nearly every cell of a fit near its aim took [`crate::approximate::MAX_PIECES`] boxes
    /// (88 "PF655 as built").
    fn partials_over_deep(&self, u: Ivl, v: Ivl) -> Option<SurfaceJet<[Ivl; 3], 4>> {
        self.def.base.exact_net()?;
        Some(BoxJet::partials(&self.def.jet::<5, 6, 5>(u, v)))
    }

    fn deep_is_costly(&self) -> bool {
        true
    }
}

mod fast;
mod forms;
mod pole;

#[cfg(test)]
mod tests;
