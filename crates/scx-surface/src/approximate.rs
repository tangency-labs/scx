// Written for solidcorex. Apache-2.0.
//! A surface given as a function, approximated by a NURBS net with a bound per span (FT7;
//! 01 C10, 77 row FT7).
//!
//! A user's surface, or a procedural definition (offset, sweep, in-volume image), is a
//! [`SurfaceFn`]: its uv domain, where it may be less smooth, and its point evaluated over any
//! scalar with sine and cosine ([`Trig`]). [`approximate`] gives the polynomial tensor spline
//! of the aim's degrees that interpolates it at the Greville points of its knots (CN3), with
//! the fewest cells the halving search below finds whose *certified* same-parameter distance
//! `sup |F(u, v) - S(u, v)|` is within the aim, and every cell's bound. A function known only
//! in `f64` is a [`SurfaceFnF64`]: [`approximate_sampled`] runs the same search on sampled
//! distances and returns every cell [`Bound::Unproven`], never certified (01 C10).
//!
//! # The search
//!
//! It starts with one cell between each two neighbouring joints of the source
//! ([`SurfaceFn::joints`]; one span each way for a source with none), as the pin's
//! `certified_offset` starts its net at the base's breakpoints (`offset/construction/sheets.rs`,
//! row PF2212): no cell across a joint can close on the source's step, so every joint is a
//! break of the last fit anyway, and placing them first saves the rounds and the knots the
//! halving spends finding them. Each round evaluates the source at the
//! Greville points of both knot vectors (each end exactly the domain's), interpolates the grid
//! (`scx_nurbs_surface::fit::interpolate_level`), and bounds every cell. It stops when every cell
//! is within the aim ([`Ended::Within`]), when even the next knots of the largest rank alone
//! would pass the cap ([`Ended::Cap`]: [`MAX_CONTROL_POINTS`], or for a source with joints
//! [`MAX_SPANS`] spans each way, whichever allows more), when no certificate can come
//! within the aim ([`Ended::Floor`]), or when a middle has no floating-point room
//! ([`Ended::NoRoom`]). The result is the last fit made, whatever stopped it.
//!
//! Otherwise it halves spans, per direction. Every cell has a *rank*, a bound of its distance
//! that does not depend on the aim, and a *lead*, the size of its error the knots follow (at
//! most the rank, and not depending on the aim either), split into a `u` share and a `v`
//! share. A `u` span's rank is the largest `u` share over its column of cells, a `v` span's the
//! largest `v` share over its row. Every span of either direction whose rank is at least
//! [`SPLIT`] times the largest is halved at its middle. Several knots a round, so the rounds grow as the logarithm of the
//! spans, not as the spans (FT3's one knot a round, squared by the second direction, would
//! make the work cubic in the spans). Where those knots would take the net past the cap, the
//! fraction moves halfway to one (3/4, 7/8, and so on) until they fit, so a fit near the cap
//! halves its worst spans rather than stopping (77 "`FT7c` as built").
//!
//! [`approximate_deferred`]'s sampled measure splits as the pin's sampled fit does
//! (`sampled_offset`, row PF4513): every cell past the aim ranks by its bound in the
//! direction its source bends more, and every such span is halved that round; where that would
//! pass the cap the cut rises from there as above, the worst first.
//!
//! A source that is only once differentiable across a break (an offset, across a knot of a
//! cubic base) says so ([`SurfaceFn::joints`]). A span with such a joint inside is cut at the
//! joint nearest its middle rather than at the middle, and the joint is a knot of multiplicity
//! `p - 1`, so the fit is once differentiable there too. Across a simple knot it is `p - 1`
//! times differentiable, and can only close on a step of the source's second derivative by
//! halving beside it, one level for each factor 4 of the error (88 "PF655 as built").
//! A joint where the source is only continuous, its first derivative stepping (an offset
//! across a knot where the base is only once differentiable, [`SurfaceFn::kinks`]), is a knot
//! of multiplicity `p`: a net once differentiable there closes on the step only by halving
//! towards it down to the aim, with partials far past the shape's (PF1511).
//!
//! The ranks depend only on the fit, which depends only on the knots, and the cap is fixed, so
//! the sequence of fits is the same for every aim and the aim only decides where it stops: a
//! looser aim's knots are among a tighter one's.
//!
//! # The certificate of a cell
//!
//! Research 55's interval Taylor model, as FT3 takes it, over boxes of uv. On a box
//! `[a, b] x [c, d]` of widths `hu`, `hv` inside one cell, with `g = F - S`:
//!
//! `|g(u, v)| <= max |g(corners)| + hu^2 / 8 sup |g_uu| + hv^2 / 8 sup |g_vv|`.
//!
//! The bilinear interpolant of the corners is at most the largest of them, and `g` less it is
//! `(g - I_u g) + I_u (g - I_v g)`: the linear interpolation error along `u` (at most
//! `hu^2 / 8 sup |g_uu|`, in any norm, by the sign-definite Peano kernel), and along `v` on the
//! two `u` ends, interpolated. No mixed partial is needed. The same bound on `q = |g|^2`, and
//! the direct enclosure of `|g|`, are taken too; the smallest holds.
//!
//! The source's enclosures over the box are [`SurfaceFn::partials_over`] (by default one
//! evaluation over a bivariate interval jet of total order 3), and at the box's centre
//! [`SurfaceFn::partials_at`] (the same to order 2, all the centred forms below read there).
//! The fit's are the centred Taylor form of its polynomial piece
//! (`NurbsSurface::partials_over_piece`, NS4). `|g|` at a corner is enclosed at the point.
//!
//! `g_uu` over the box is enclosed twice: `F_uu - S_uu` over it, and the mean-value form about
//! the box's centre `m`, `g_uu(m) + g_uuu [a - m_u, b - m_u] + g_uuv [c - m_v, d - m_v]`, the
//! partials at `m` enclosed at the point and the third partials over the box; the two met.
//! `F_uu` and `S_uu` each vary by `O(h)` over a box of width `h`, so their difference is
//! `O(h)` wide where `g_uu` itself is `O(h^2)`: the first alone makes the bound fall as `h^3`
//! where the error falls as `h^4`, the second keeps it `h^4` (77 "`FT7c` as built"). The same
//! for `g_vv`, `g_u`, `g_v` and `g`. The form needs `g_uu` continuous on the box with its
//! derivative enclosed on each smooth part, so a box crosses no break, where `F` may fail to
//! be three times differentiable.
//!
//! A source may also give its partials over the box to order 4, tighter and costlier
//! ([`SurfaceFn::partials_over_deep`]; the in-volume image's series, research 75 §13.79,
//! and an offset of a net). With them a box writes `g` as its Taylor form about the centre, the fit subtracted term by
//! term: below order 4 the coefficients are `F`'s and `S`'s partials at the centre,
//! differenced as points, and the order-4 remainder is `F`'s deep enclosures less `S`'s over
//! the box. Where the fit matches `F`'s low-order terms they cancel exactly, so each partial
//! `(a, b)` of `g` is enclosed `O(h^(4-a-b))` wide whatever the size of `F`'s own partials;
//! the difference of enclosures over the box keeps `F`'s variation across it and floors the
//! bound at `h^3`. The form is met with the cheaper enclosures (research 75 §13.79b).
//!
//! A box takes them where its bound from the cheaper ones is past what the search needs, but
//! not past [`REACH`] times it (for the first boxes always, so the rank does not depend on the
//! aim), unless its parent took them and they did not bring its bound to [`TIGHTEN`] of the
//! cheaper. Whether they help is a property of the source and the region, not of the box's
//! size: where the cheaper enclosure is held up by a source whose interval evaluation repeats
//! little, the first try fails and the descendants pay nothing more. A box farther past what
//! is needed is halved whatever they give.
//!
//! Where they cost several boxes of the cheaper ([`SurfaceFn::deep_is_costly`]; an offset's
//! do), a cell's first boxes do not take them, since most small fits close without, and a half
//! takes them only within [`COSTLY_REACH`] of what is needed (88 "PF655 as built"). The first
//! boxes' bounds from the cheaper ones are then far past the error (40 to 1100 times the final
//! bound on a loft side's offset), and the round that ends within the aim halves every cell's
//! first box once or more to prove it, its halves taking the deep enclosures: on a random
//! 14-gon loft's shell that proof was half of the op. Where the cell's lead is within the aim,
//! so the cell is likely to close, a first box takes the deep enclosures before it is halved,
//! and most then close without halving (88 "offset-fit-cert-4 slice 1 as built"). The rank is
//! still the cheaper bound's (the deep one is asked for only past the first boxes, with the
//! aim), so the knots do not move.
//!
//! What a box takes of the source, these and the cheaper ones, does not depend on the fit and
//! is kept, so a box the next round meets again (its cell's knots unchanged) takes it with the
//! new fit without asking the source again. Near the aim few cells change from one round to
//! the next (88 "PF655 as built").
//!
//! The cell is cut first at the source's breaks inside it. The box with the largest bound is
//! halved in the direction of its larger share, a child never above its parent, until the
//! cell's bound is within the aim, within [`CLOSE`] of the largest `|g|` found at a point, or
//! the cell has [`MAX_PIECES`] boxes. The cell's rank is the largest bound of its first boxes
//! (at least its certified bound, and independent of the aim). It is split between the
//! directions by that box's *bends*: in `u`, the geometric mean of the bound's `u` term,
//! `hu^2 / 8 sup |g_uu|`, and the same term at the centre alone, `hu^2 / 8 |g_uu(m)|`;
//! the `v` bend likewise. The bound's term carries the width of its enclosure over the box,
//! and some of that width is the other direction's: the mean-value form adds
//! `g_uuv [c - m_v, d - m_v]` to `g_uu`, which halving `v` shrinks and halving `u` does not.
//! On a strongly twisted patch's offset that sent most of the halving along `u` while the
//! error lay along `v` (a random 14-gon loft's side offset took 239 by 142 spans to close).
//! The centre's term is the error's own bend there, but alone it can be near zero by chance;
//! the mean of the two keeps both. Only the knots move: every bound is the same certificate
//! (88 "offset-fit-cert slice 1 as built").
//!
//! The cell's lead is the largest `|g|` at that box's corners plus its two bends, at most the
//! rank: the bound's form with each term's enclosure width met by the error's own bend at the
//! centre. Where the cheaper enclosures are much wider than the error (an offset's
//! first boxes, which do not take the deep ones), the rank of a cell already far within any
//! aim can be hundreds of times its error, and halving by ranks then refined thousands of such
//! cells a round while the one cell past the aim, whose rank was tighter, waited three rounds
//! (a random 14-gon loft's side offset). A cell whose lead is not positive gives its rank.
//! Again only the knots move (88 "offset-fit-cert slice 2 as built").
//!
//! A round needs only its answer, whether every cell is within the aim, and the ranks, so it
//! takes every cell's first boxes before it halves any. If a cell is then surely past the aim
//! the round is over. Otherwise the cells are finished from the largest lead down (a lead
//! that is not positive giving the rank, as for the halving; then the larger rank, then the
//! first in order where two tie), and the round is over at the first that ends past the aim:
//! the lead is the cell's likely error, so a cell past the aim tends to come first. The order
//! decides only how much is finished: a round is within the aim when every cell's branch and
//! bound ends within it, whatever the order, and the cells left open have their leads and
//! ranks already, so the next knots are the same as if every cell had been finished (88
//! "offset-fit-cert-4 slice 1 as built"). Near the rounding, where a finished cell's bound may stop the search,
//! every cell is finished ([`NEAR_FLOOR`]; 88 "PF719 as built").
//!
//! The halving also stops once the cell is surely past the aim: the lower end of `|g|` at one
//! of its points is above both the aim and [`FLOOR_UNITS`] widths of its point enclosures, so
//! no certificate can bring it within the aim and its bound is not at the rounding. Its bound
//! is then its boxes' so far, and its rank is unchanged, so the knots are too. Where the search
//! stops past the aim, every cell left open is taken up where it stood and finished, so every
//! bound it reports is the full branch and bound's. Most of FT7's work had been that halving in cells whose fit
//! was still far from the aim, in rounds the aim never accepts (77 "`FT7c` as built").
//!
//! A cell past the aim whose bound is within [`FLOOR_UNITS`] widths of its point enclosures
//! is at the rounding of the evaluation, as is an aim under half the width of the source's own
//! enclosure at a corner of the domain (the fit interpolates there): the search then stops
//! ([`Ended::Floor`]).
//!
//! # Against 01 C10
//!
//! - `SurfaceFn::eval` is generic over [`Trig`] (FT3's `CurveFn`), not a `JetScalar`, and
//!   gives `D` coordinates; the domain is an [`Extent2d`].
//! - `approximate` returns an [`Approximation`] (the surface, every cell's [`Bound`] with its
//!   uv, why it stopped), not a pair; the f64-only path is its own trait and function.
//! - The aim is an `f64` in the source's units, as FT3's.

use core::cmp::Ordering;
use std::collections::btree_map::Entry;
use std::collections::hash_map::Entry as HashEntry;
use std::collections::{BTreeMap, BinaryHeap, HashMap};

use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::cert::Method;
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, round_up};
use scx_num::jet::{SurfaceJet, norm};
use scx_num::trig::{Ranged, Trig};
use scx_nurbs::fit::{CLOSE, FLOOR_UNITS};
use scx_nurbs::{Approach, KnotVector, MAX_DEGREE, NurbsError};
use scx_nurbs_surface::fit::{SurfaceFitError, interpolate_level};
use scx_nurbs_surface::{About, Net, NurbsSurface, NurbsSurfaceError, ParamAxis};

pub(crate) use box_jet::{BoxJet, factorial};
pub(crate) use by_pieces::{PieceBound, PieceProof};

mod box_jet;
mod by_pieces;

use core::fmt;

#[cfg(test)]
mod tests;

/// The most control points the net may have: the search stops ([`Ended::Cap`]) rather than
/// add knots past it. 256 x 256.
pub const MAX_CONTROL_POINTS: usize = 65_536;

/// The most spans each way a net of a source with joints may have, where that allows more
/// than [`MAX_CONTROL_POINTS`]: the pin's `MAX_SPANS` of its certified offset
/// (`offset/construction/sheets.rs`), whose net starts at the base's breakpoints. A dense
/// base (a 128-span fill) has as many joints as [`MAX_CONTROL_POINTS`] allows control points
/// each way, so its offset's net would stop at the cap before it closed (row PF2212).
pub const MAX_SPANS: usize = 2048;

/// The most boxes the branch and bound cuts one cell into before it gives the bound it has
/// reached (still a bound; past the aim, the cell's spans are halved).
pub const MAX_PIECES: usize = 64;

/// A span is halved when its rank is at least this fraction of the largest span rank (module
/// docs).
pub const SPLIT: f64 = 0.5;

/// The points per side of the grid [`approximate_sampled`] measures a cell at: `n + 1` by
/// `n + 1`, the corners included.
pub const SAMPLE_STEPS: usize = 4;

/// A surface as a function of its parameters, for [`approximate`].
pub trait SurfaceFn<const D: usize> {
    /// The uv domain: the net has the same.
    fn domain(&self) -> Extent2d;

    /// Parameters of `axis` where the surface may fail to be three times differentiable, in
    /// increasing order (repeats allowed): no box of the certificate crosses one. Empty for a
    /// surface smooth over its domain.
    fn breaks(&self, axis: ParamAxis) -> &[f64];

    /// The breaks of `axis`, strictly increasing, where the surface is not known to be twice
    /// differentiable: the search cuts there first, and the net is only once differentiable
    /// across one it cuts at (module docs). None by default.
    fn joints(&self, _axis: ParamAxis) -> &[f64] {
        &[]
    }

    /// The joints of `axis` (a subset of [`Self::joints`]) where the surface is only
    /// continuous: its first partial steps there (an offset across a knot where the base is
    /// only once differentiable), and the net takes the knot `p` times, continuous but not
    /// differentiable across it (module docs). None by default.
    fn kinks(&self, _axis: ParamAxis) -> &[f64] {
        &[]
    }

    /// The kinks of `axis` (a subset of [`Self::kinks`]) across which the first partial is one
    /// value all the same, and its derivative steps (an offset at an ellipse's axes, row
    /// PF12341). The net is only continuous at a kink, and turns there by its fit's error; at
    /// these its two sides are fitted to one ([`interpolate_level`]). None by default.
    fn level_kinks(&self, _axis: ParamAxis) -> &[f64] {
        &[]
    }

    /// The directions, u then v, in which the surface closes on itself smoothly across its
    /// domain's two ends: its points and first partials at one end are those at the other (an
    /// offset of a net that closes smoothly). The net is then closed across that seam, its end
    /// points one and its end derivatives one ([`close_seams`]). Neither by default.
    fn seams(&self) -> [bool; 2] {
        [false; 2]
    }

    /// [`Self::eval`] in `f64`, for a measure that reads points only
    /// ([`approximate_deferred`]'s samples): a source may read them faster, rounded
    /// differently (an offset of a net on the net's patches, row PF4462). [`Self::eval`] by
    /// default.
    fn eval_f64(&self, u: f64, v: f64) -> [f64; D] {
        self.eval(u, v)
    }

    /// [`Self::eval_f64`] at each point of the grid `us x vs`, into `out` row by row
    /// (`out[i * vs.len() + j]` at `(us[i], vs[j])`): a source may share work along each
    /// line (row PF4513). Point by point by default.
    fn eval_grid_f64(&self, us: &[f64], vs: &[f64], out: &mut Vec<[f64; D]>) {
        out.clear();
        for &u in us {
            out.extend(vs.iter().map(|&v| self.eval_f64(u, v)));
        }
    }

    /// `F(u, v)`; over intervals (or jets), an enclosure over them.
    fn eval<T: Trig>(&self, u: T, v: T) -> [T; D];

    /// Enclosures over the box `u x v` of `F` and of its partials to total order 3 (a box of
    /// zero width a point): by default one evaluation of [`SurfaceFn::eval`] over a
    /// bivariate interval jet. A definition with a tighter enclosure (an offset through its
    /// base's partials, research 55) may give it; it must hold every partial at every point
    /// of the box.
    fn partials_over(&self, u: Ivl, v: Ivl) -> SurfaceJet<[Ivl; D], 3> {
        BoxJet::partials(&self.eval(BoxJet::<4>::variable(u, 0), BoxJet::<4>::variable(v, 1)))
    }

    /// [`SurfaceFn::partials_over`] to total order 2 alone, for a reader of no more ([`jet_of`]):
    /// by default those of its order 3.
    fn partials2_over(&self, u: Ivl, v: Ivl) -> SurfaceJet<[Ivl; D], 2> {
        let j = self.partials_over(u, v);
        SurfaceJet::from_fn(|i, k| j.get(i, k).unwrap_or([Ivl::whole(); D]))
    }

    /// Enclosures at the point `(u, v)` of `F` and of its partials to total order 2, what the
    /// certificate reads at a box's centre: by default one evaluation of
    /// [`SurfaceFn::eval`] over a bivariate interval jet of order 2. The same rule as
    /// [`SurfaceFn::partials_over`] for a definition that gives its own.
    fn partials_at(&self, u: f64, v: f64) -> SurfaceJet<[Ivl; D], 2> {
        BoxJet::partials(&self.eval(
            BoxJet::<3>::variable(Ivl::from(u), 0),
            BoxJet::<3>::variable(Ivl::from(v), 1),
        ))
    }

    /// Enclosures over the box of `F` and of its partials to total order 4, tighter than
    /// [`SurfaceFn::partials_over`] gives but costlier, or `None` (the default: there are
    /// none). The certificate takes the order-4 ones as the remainder of the Taylor form of
    /// `F - S` about the box's centre, and meets the others with the cheaper ones (module
    /// docs). A box takes them only where the cheaper ones leave its bound past what the
    /// search needs and its parent's did not fail to tighten. The same rule: every partial at
    /// every point of the box.
    fn partials_over_deep(&self, u: Ivl, v: Ivl) -> Option<SurfaceJet<[Ivl; D], 4>> {
        let _ = (u, v);
        None
    }

    /// Whether [`partials_over_deep`](Self::partials_over_deep) costs several times
    /// [`partials_over`](Self::partials_over), so the search asks for it later (module docs).
    /// The same for every box. False by default.
    fn deep_is_costly(&self) -> bool {
        false
    }

    /// Whether a box's first evaluation takes [`partials_over_deep`](Self::partials_over_deep)
    /// at once, where it is not costly, and reads its cheaper enclosures from it (lowered to
    /// order 3 over the box, and the order-3 jet at the centre lowered to order 2) instead of
    /// evaluating [`partials_over`](Self::partials_over) and
    /// [`partials_at`](Self::partials_at) as well. Both are enclosures of the same partials of
    /// the same definition, so either certifies the bound; they may differ in rounding (the
    /// deeper jet carries its series' remainders one order further), so a fit whose boxes take
    /// them at once may place its knots differently by rounding. False by default; a source
    /// opts in where measured cheaper (a path sweep's motion, SD25).
    fn deep_serves_partials(&self) -> bool {
        false
    }
}

/// A surface known only by its points in `f64`, for [`approximate_sampled`]: nothing about
/// it can be proved, so every bound is [`Bound::Unproven`].
pub trait SurfaceFnF64<const D: usize> {
    /// The uv domain: the net has the same.
    fn domain(&self) -> Extent2d;

    /// `F(u, v)`.
    fn eval(&self, u: f64, v: f64) -> [f64; D];
}

/// The point and partials to order 2 of `f` over every `(u, v)` in `uv`, certified: the box
/// cut at `f`'s breaks inside it ([`SurfaceFn::breaks`], where it may fail to be three times
/// differentiable), each part's partials enclosed ([`SurfaceFn::partials2_over`]), the hull of
/// the parts. `None` where a part's enclosure is not finite.
pub(crate) fn jet_of<F: SurfaceFn<3>>(f: &F, uv: Extent2d) -> Option<crate::patch::Jet> {
    let cuts = |axis: ParamAxis, lo: f64, hi: f64| {
        let mut c = vec![lo];
        c.extend(f.breaks(axis).iter().copied().filter(|&k| lo < k && k < hi));
        // A box of no width along `axis` (a point's) is one part of no width.
        c.push(hi);
        c
    };
    let (lo, hi) = (uv.min(), uv.max());
    let (cu, cv) = (
        cuts(ParamAxis::U, lo.x, hi.x),
        cuts(ParamAxis::V, lo.y, hi.y),
    );
    let mut out: Option<crate::patch::Jet> = None;
    for u in cu.windows(2) {
        for v in cv.windows(2) {
            let (&[u0, u1], &[v0, v1]) = (u, v) else {
                continue;
            };
            let j = f.partials2_over(Ivl::new(u0, u1), Ivl::new(v0, v1));
            let at = |i, k| {
                j.get(i, k)
                    .map(|[x, y, z]| scx_num::vector3d::Vec3::new(x, y, z))
            };
            let part = crate::patch::Jet {
                p: at(0, 0)?,
                su: at(1, 0)?,
                sv: at(0, 1)?,
                suu: at(2, 0)?,
                suv: at(1, 1)?,
                svv: at(0, 2)?,
            };
            if !part.is_finite() {
                return None;
            }
            out = Some(out.map_or(part, |o| o.hull(&part)));
        }
    }
    out
}

/// What an approximation is asked for.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceAim {
    /// The distance from the source, at the same parameters, every cell is to be within: in
    /// the source's units.
    pub within: f64,
    /// The net's degrees `(u, v)`, each `1..=MAX_DEGREE`.
    pub degrees: (usize, usize),
}

/// A cell's bound of `|F(u, v) - S(u, v)|` over it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Bound {
    /// Proved: the distance is at most `bound` at every point of the cell, every rounding
    /// included.
    Certified {
        /// The bound.
        bound: f64,
        /// How it was proved ([`Method::Interval`]: the branch and bound).
        method: Method,
    },
    /// Not proved: the largest distance at the samples, for a source known only in `f64`.
    Unproven {
        /// The largest sampled distance.
        sampled: f64,
    },
}

impl Bound {
    /// The number: the bound, or the largest sampled distance.
    #[must_use]
    pub const fn value(&self) -> f64 {
        match *self {
            Self::Certified { bound, .. } => bound,
            Self::Unproven { sampled } => sampled,
        }
    }

    /// Whether it is proved.
    #[must_use]
    pub const fn is_certified(&self) -> bool {
        matches!(self, Self::Certified { .. })
    }
}

/// A cell of the net (one span of each direction) and its bound.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CellBound {
    /// The cell's uv.
    pub uv: Extent2d,
    /// Its bound.
    pub bound: Bound,
}

/// Why the search stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Ended {
    /// Every cell within the aim.
    Within,
    /// The next fit would pass the cap ([`MAX_CONTROL_POINTS`], or [`MAX_SPANS`] each way
    /// for a source with joints).
    Cap,
    /// No fit can be proved within the aim: the aim is under the rounding of the source's own
    /// enclosures.
    Floor,
    /// A middle had no floating-point room inside its span.
    NoRoom,
}

impl fmt::Display for Ended {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Within => "every cell is within the aim",
            Self::Cap => "the next fit would need more control points than the cap",
            Self::Floor => "no fit can be proved within the aim",
            Self::NoRoom => "a middle had no floating-point room inside its span",
        })
    }
}

/// An approximation and its bounds ([`approximate`], [`approximate_sampled`]).
#[derive(Debug, Clone, PartialEq)]
pub struct Approximation<const D: usize> {
    /// The last fit made: polynomial, clamped, of the aim's degrees, on the source's domain,
    /// its interior knots simple but at the source's joints ([`SurfaceFn::joints`]).
    pub surface: NurbsSurface<D>,
    /// Every cell's bound, `u` span first: the cell of `u` span `i` and `v` span `j` is at
    /// `i * nv + j`, `nv` the `v` spans.
    pub cells: Vec<CellBound>,
    /// The largest of the cells' bounds.
    pub bound: Bound,
    /// How many fits were made.
    pub fits: usize,
    /// Why the search stopped.
    pub ended: Ended,
}

/// Why a surface cannot be approximated. Errors follow research 62 §10: a kind, a stable
/// name, a one-frame Display.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ApproximateError {
    /// The aim's distance is not finite and positive. `Refused`.
    Aim {
        /// The distance asked.
        within: f64,
    },
    /// A degree is not `1..=MAX_DEGREE`. `Refused`.
    Degree {
        /// The degree asked.
        degree: usize,
    },
    /// The domain is not finite or has no width in a direction, or lies so many periods out that
    /// the source's breaks on it cannot be told. `Refused`.
    Domain,
    /// The source is not finite at a parameter of the grid or the samples. `Refused`.
    SourceNotFinite {
        /// The `u`.
        u: f64,
        /// The `v`.
        v: f64,
    },
    /// The halving ran in on a place of the source no knot answers (a step, or a pole its
    /// partials have no limit at) until the breaks there were a few roundings apart: the
    /// averages of so close knots, the points to interpolate at, fall together. `Refused`.
    RunsIn,
    /// The knots could not be built. A context frame over the cause.
    Knots(NurbsError),
    /// The interpolation failed. A context frame over the cause.
    Fit(SurfaceFitError),
    /// The fit could not be evaluated or enclosed. A context frame over the cause.
    Surface(NurbsSurfaceError),
    /// The budget ran out (one unit per evaluation of the source).
    Exhausted(Exhausted),
    /// The caller stopped the search.
    Stopped(Stopped),
    /// A step failed through the module's own fault. A bug.
    Defect {
        /// The step that failed.
        why: &'static str,
    },
}

impl ApproximateError {
    /// The kind (62 §10).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Aim { .. }
            | Self::Degree { .. }
            | Self::Domain
            | Self::RunsIn
            | Self::SourceNotFinite { .. } => ErrorKind::Refused,
            Self::Knots(e) => e.kind(),
            Self::Fit(e) => e.kind(),
            Self::Surface(e) => e.kind(),
            Self::Exhausted(e) => e.kind(),
            Self::Stopped(e) => e.kind(),
            Self::Defect { .. } => ErrorKind::Defect,
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Aim { .. } => "approximate_aim",
            Self::Degree { .. } => "approximate_degree",
            Self::Domain => "approximate_domain",
            Self::SourceNotFinite { .. } => "approximate_source_not_finite",
            Self::RunsIn => "approximate_runs_in",
            Self::Knots(_) => "approximate_knots",
            Self::Fit(_) => "approximate_fit",
            Self::Surface(_) => "approximate_surface",
            Self::Exhausted(_) => "exhausted",
            Self::Stopped(_) => "stopped",
            Self::Defect { .. } => "defect",
        }
    }
}

impl fmt::Display for ApproximateError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Aim { within } => write!(f, "the aim {within} is not finite and positive"),
            Self::Degree { degree } => write!(f, "the degree {degree} is not 1 to {MAX_DEGREE}"),
            Self::Domain => f.write_str("the domain is not finite or has no width"),
            Self::SourceNotFinite { u, v } => {
                write!(f, "the source is not finite at ({u}, {v})")
            }
            Self::RunsIn => f.write_str(
                "the source steps or turns at one place faster than any knots can follow",
            ),
            Self::Knots(_) => f.write_str("the knots of the approximation could not be built"),
            Self::Fit(_) => f.write_str("the interpolation of the approximation failed"),
            Self::Surface(_) => f.write_str("the approximation could not be enclosed"),
            Self::Exhausted(_) => f.write_str("the approximation's budget ran out"),
            Self::Stopped(_) => f.write_str("the approximation was stopped"),
            Self::Defect { why } => write!(f, "approximation defect: {why}"),
        }
    }
}

impl std::error::Error for ApproximateError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Knots(e) => Some(e),
            Self::Fit(e) => Some(e),
            Self::Surface(e) => Some(e),
            Self::Exhausted(e) => Some(e),
            Self::Stopped(e) => Some(e),
            _ => None,
        }
    }
}

impl From<NurbsError> for ApproximateError {
    fn from(e: NurbsError) -> Self {
        Self::Knots(e)
    }
}

impl From<SurfaceFitError> for ApproximateError {
    fn from(e: SurfaceFitError) -> Self {
        Self::Fit(e)
    }
}

impl From<NurbsSurfaceError> for ApproximateError {
    fn from(e: NurbsSurfaceError) -> Self {
        Self::Surface(e)
    }
}

impl From<Exhausted> for ApproximateError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for ApproximateError {
    fn from(e: Stopped) -> Self {
        Self::Stopped(e)
    }
}

/// `source` approximated by the polynomial tensor spline of the aim's degrees on its domain
/// that interpolates it at the Greville points of its knots, with the fewest cells the halving
/// search of the module docs finds within the aim of the source at every parameter, each
/// cell's bound certified.
///
/// The result is always the last fit made, with its cells' bounds and why the search stopped:
/// [`Ended::Within`] unless it reached [`MAX_CONTROL_POINTS`], the aim is under the
/// certificate's floor, or a span has no floating-point room.
///
/// # Errors
///
/// [`ApproximateError::Aim`], [`ApproximateError::Degree`] and [`ApproximateError::Domain`]
/// for the aim and the domain; [`ApproximateError::SourceNotFinite`]; those of the knots, the
/// fit and its enclosures; [`ApproximateError::Exhausted`] and [`ApproximateError::Stopped`]
/// (one unit of the budget per evaluation of the source: a point, or one jet over a box).
pub fn approximate<const D: usize>(
    source: &impl SurfaceFn<D>,
    aim: &SurfaceAim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Approximation<D>, ApproximateError> {
    search(
        &mut Certified::new(source),
        aim,
        Limits::DEFAULT,
        budget,
        stop,
    )
}

/// [`approximate`] for a source known only in `f64`: the same interpolation and halving, each
/// cell measured at `(SAMPLE_STEPS + 1)^2` points, every bound [`Bound::Unproven`] and the
/// search stopping when every sampled distance is within the aim. A sample decides nothing
/// about the points between (01 C10).
///
/// # Errors
///
/// As [`approximate`] (one unit of the budget per sample).
pub fn approximate_sampled<const D: usize>(
    source: &impl SurfaceFnF64<D>,
    aim: &SurfaceAim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Approximation<D>, ApproximateError> {
    search(&mut Sampled(source), aim, Limits::DEFAULT, budget, stop)
}

/// [`approximate`] under [`scx_num::Proofs::Defer`] (research 99 §9.1a option (b), row
/// PF2827): the same interpolation, joints, seams and halving, each cell judged by the pin's
/// sampled rule instead of the certificate: [`STATED_FACTOR`] times the largest `|F - S|` at
/// the middles of [`STATED_SAMPLES`] by [`STATED_SAMPLES`] equal parts of the cell (the pin's
/// `sampled_offset` with "Certify geometry" off, `offset/construction/sheets.rs`, #25785).
/// Every bound is [`Bound::Unproven`] with that stated value, an estimate, not a bound; the
/// search ends [`Ended::Within`] when every cell states within the aim. No certificate is
/// taken; the proof is owed by the caller (`Owed::OffsetFit` for an offset).
///
/// # Errors
///
/// As [`approximate`] (one unit of the budget per sample).
pub fn approximate_deferred<const D: usize>(
    source: &impl SurfaceFn<D>,
    aim: &SurfaceAim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Approximation<D>, ApproximateError> {
    search(&mut Stated(source), aim, Limits::DEFAULT, budget, stop)
}

/// When a search with a coarser aim to fall back on ([`approximate_budgeted`]) gives up at its aim.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum GiveUp {
    /// Past [`KNOTS_PER_FIRST_SPAN`] knots in a direction for each of the source's first spans
    /// there, never under [`LEAST_KNOT_BUDGET`]: the pin's `offset_net` with `budgeted` (#33805).
    AtKnots,
    /// Past that budget, and only where the next net would pass [`MAX_CAPPED_POINTS`] or the
    /// search's own cap: never where [`GiveUp::AtKnots`] does not.
    AtCap,
}

/// The most control points a search under [`GiveUp::AtCap`] takes past the knot budget, whatever
/// joints its source has: twice [`MAX_CONTROL_POINTS`]. A choice between two measurements, not
/// derived: the offset wall of a pipe through sixteen circles needs 89,000 within half the default
/// resolution and is kept; a net of 265,000 was fitted and the body on it then refused, the search
/// for crossings between its faces at its ceiling (PF10044).
pub const MAX_CAPPED_POINTS: usize = 2 * MAX_CONTROL_POINTS;

/// [`approximate`] (`deferred`: [`approximate_deferred`]) for a caller with a coarser aim to fall
/// back on: `None` where the search gives up as `give_up` says. A fit that is had is the plain
/// search's, bit for bit.
///
/// # Errors
///
/// As [`approximate`].
pub fn approximate_budgeted<const D: usize>(
    source: &impl SurfaceFn<D>,
    aim: &SurfaceAim,
    (deferred, give_up): (bool, GiveUp),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Approximation<D>>, ApproximateError> {
    let give_up = Some((give_up, spans_of(source)));
    if deferred {
        search_budgeted(
            &mut Stated(source),
            aim,
            Limits::DEFAULT,
            give_up,
            budget,
            stop,
        )
    } else {
        search_budgeted(
            &mut Certified::new(source),
            aim,
            Limits::DEFAULT,
            give_up,
            budget,
            stop,
        )
    }
}

/// The spans of `source` each way, between its distinct [`SurfaceFn::breaks`] (the pin's
/// breakpoints of the base its knot budget counts).
fn spans_of<const D: usize>(source: &impl SurfaceFn<D>) -> [usize; 2] {
    [ParamAxis::U, ParamAxis::V].map(|axis| {
        let breaks = source.breaks(axis);
        1 + breaks.windows(2).filter(|w| w.first() != w.last()).count()
            + usize::from(!breaks.is_empty())
    })
}

/// The certified distance of a given net from `source` at the same parameters, the net's
/// domain the source's.
pub(crate) struct NetBound {
    /// The bound: within the aim where it could be proved so, else as tight as the branch and
    /// bound comes.
    pub(crate) bound: f64,
    /// A point of the net is surely past the aim: a proof from below, past the rounding.
    pub(crate) past: bool,
}

/// [`NetBound`] for `net`, whatever made it: the certificate [`approximate`] accepts its fit
/// by, on each cell of the net's own knots, cut at the source's breaks.
///
/// # Errors
///
/// As [`approximate`]'s certificate: the net's enclosures, the budget and the stop flag.
pub(crate) fn net_bound<const D: usize>(
    source: &impl SurfaceFn<D>,
    net: &NurbsSurface<D>,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NetBound, ApproximateError> {
    bound_net(&mut Certified::new(source), net, within, budget, stop)
}

/// [`approximate`] with the search's cells bounded by the source's own closed bound of a
/// piece ([`PieceBound`], [`by_pieces`]): the same search, knots and stopping rules, another
/// certificate. Every bound is certified ([`Method::Bernstein`]).
///
/// # Errors
///
/// As [`approximate`].
pub(crate) fn approximate_by_pieces(
    source: &impl PieceBound,
    aim: &SurfaceAim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Approximation<3>, ApproximateError> {
    search(
        &mut by_pieces::ByPieces::new(source),
        aim,
        Limits::DEFAULT,
        budget,
        stop,
    )
}

/// [`approximate_by_pieces`] that gives up as [`approximate_budgeted`] does (a piece bound is a
/// [`SurfaceFn`]: its breaks are its spans').
///
/// # Errors
///
/// As [`approximate`].
pub(crate) fn approximate_by_pieces_budgeted(
    source: &impl PieceBound,
    aim: &SurfaceAim,
    give_up: GiveUp,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Approximation<3>>, ApproximateError> {
    search_budgeted(
        &mut by_pieces::ByPieces::new(source),
        aim,
        Limits::DEFAULT,
        Some((give_up, spans_of(source))),
        budget,
        stop,
    )
}

/// [`net_bound`] by the source's closed bound of a piece ([`approximate_by_pieces`]'s
/// certificate). The forms bound from above; a point surely past `within` is proved, from
/// below, by each cell's first boxes (their point enclosures at the cell's corners and the
/// source's breaks), and a net with one is `past`, as by [`net_bound`]. Unlike [`net_bound`],
/// no cell is halved to look for one between those points: a net off its definition only
/// there reads with its larger bound, `ended` [`Ended::Floor`].
///
/// # Errors
///
/// As [`net_bound`].
pub(crate) fn net_bound_by_pieces(
    source: &impl PieceBound,
    net: &NurbsSurface<3>,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NetBound, ApproximateError> {
    bound_net(
        &mut by_pieces::ByPieces::new(source),
        net,
        within,
        budget,
        stop,
    )
}

/// [`net_bound_by_pieces`] with every cell the forms leave past `within` handed to the interval
/// measure's branch and bound ([`by_pieces`]'s judging): as tight as [`net_bound`] at least
/// where the forms alone are not.
///
/// # Errors
///
/// As [`net_bound`].
pub(crate) fn net_judged_by_pieces(
    source: &impl PieceBound,
    net: &NurbsSurface<3>,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NetBound, ApproximateError> {
    bound_net(
        &mut by_pieces::ByPieces::judging(source),
        net,
        within,
        budget,
        stop,
    )
}

/// [`net_bound`] by any measure.
fn bound_net<const D: usize>(
    measure: &mut impl Measure<D>,
    net: &NurbsSurface<D>,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NetBound, ApproximateError> {
    let (us, vs) = (runs(net, ParamAxis::U)?, runs(net, ParamAxis::V)?);
    let mut out = NetBound {
        bound: 0.0,
        past: false,
    };
    for &(u, i) in &us {
        measure.next_column();
        for &(v, j) in &vs {
            stop.check()?;
            let cell = Cell {
                u,
                v,
                spans: [i, j],
            };
            let mut m = measure.cell(net, cell, within, budget, stop)?;
            measure.tighten(net, cell, &mut m, within, Effort::Decide, budget, stop)?;
            measure.cell_done();
            out.bound = out.bound.max(m.bound.value());
            if m.past {
                return Ok(NetBound { past: true, ..out });
            }
        }
    }
    Ok(out)
}

/// The certified distance of `net` from its source over one of its cells, as [`gap_by`] takes it:
/// by the error forms `forms` first, then where they leave it past `within` by the interval
/// measure `boxes` too. Infinite where neither has a finite bound.
fn cell_gap<const D: usize>(
    boxes: &mut dyn Measure<D>,
    forms: Option<&mut dyn Measure<D>>,
    net: &NurbsSurface<D>,
    cell: Cell,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, ApproximateError> {
    let mut one = |m: &mut dyn Measure<D>| -> Result<f64, ApproximateError> {
        let mut got = m.cell(net, cell, within, budget, stop)?;
        m.tighten(net, cell, &mut got, within, Effort::Tighten, budget, stop)?;
        m.cell_done();
        let b = got.bound.value();
        Ok(if b.is_nan() { f64::INFINITY } else { b })
    };
    let bound = match forms {
        Some(f) => one(f)?,
        None => f64::INFINITY,
    };
    Ok(if bound > within {
        bound.min(one(boxes)?)
    } else {
        bound
    })
}

/// The pieces a net's gap is proved on one by one: its runs between knots each way, cut at the
/// source's breaks too, so that what a coarse net missed in one piece of its source is not said
/// of the pieces beside it.
#[derive(Debug, Clone)]
pub(crate) struct NetCells {
    us: Vec<Run>,
    vs: Vec<Run>,
}

impl NetCells {
    /// # Errors
    ///
    /// The knots' own.
    pub(crate) fn of<const D: usize>(
        source: &impl SurfaceFn<D>,
        net: &NurbsSurface<D>,
    ) -> Result<Self, ApproximateError> {
        let cut = |axis| -> Result<Vec<Run>, ApproximateError> {
            let mut breaks = source.breaks(axis).to_vec();
            breaks.sort_by(f64::total_cmp);
            breaks.dedup();
            let mut out = Vec::new();
            for ((lo, hi), span) in runs(net, axis)? {
                let mut from = lo;
                for &t in breaks.iter().filter(|&&t| lo < t && t < hi) {
                    out.push(((from, t), span));
                    from = t;
                }
                out.push(((from, hi), span));
            }
            Ok(out)
        };
        Ok(Self {
            us: cut(ParamAxis::U)?,
            vs: cut(ParamAxis::V)?,
        })
    }

    pub(crate) const fn len(&self) -> usize {
        self.us.len() * self.vs.len()
    }

    /// The places of the cells that meet one of `boxes` ([`NetCells::met`]), in its order.
    pub(crate) fn places<'a>(&'a self, boxes: &'a [Extent2d]) -> impl Iterator<Item = usize> + 'a {
        self.met(boxes).map(|(at, _)| at)
    }

    /// The cells that meet one of `boxes`, borders included, each once, with its place among
    /// all of them.
    fn met<'a>(&'a self, boxes: &'a [Extent2d]) -> impl Iterator<Item = (usize, Cell)> + 'a {
        let meets = |(a, b): (f64, f64), lo: f64, hi: f64| a <= hi && lo <= b;
        self.us.iter().enumerate().flat_map(move |(i, &(u, su))| {
            self.vs
                .iter()
                .enumerate()
                .filter(move |(_, (v, _))| {
                    boxes
                        .iter()
                        .any(|b| meets(u, b.x_min(), b.x_max()) && meets(*v, b.y_min(), b.y_max()))
                })
                .map(move |(j, &(v, sv))| {
                    let cell = Cell {
                        u,
                        v,
                        spans: [su, sv],
                    };
                    (i * self.vs.len() + j, cell)
                })
        })
    }
}

/// Proves one piece of a net, charged to the budget it is given.
pub(crate) type ProveCell<'a> = dyn FnMut(&mut Budget) -> Result<f64, ApproximateError> + 'a;

/// The bound of the piece of a net at this place among [`NetCells`]: a kept one, or what the
/// proof handed in gives.
pub(crate) type KeepCell<'a> =
    dyn Fn(usize, &mut Budget, &mut ProveCell<'_>) -> Result<f64, ApproximateError> + 'a;

/// [`net_gap_by_pieces`] over the pieces of `net` that meet one of `boxes` alone (row PF7877),
/// or [`net_gap`] where `by_forms` is false. Each cell is bounded apart from the others, so its
/// bound and its work are the same whichever cells are asked with it, and `kept`, the cell's
/// earlier answer, may stand for it: `keep(cell, prove)` gives the kept bound or runs `prove`.
///
/// # Errors
///
/// As [`net_gap`].
pub(crate) fn net_gap_about(
    source: &impl PieceBound,
    by_forms: bool,
    net: &NurbsSurface<3>,
    (cells, boxes): (&NetCells, &[Extent2d]),
    within: f64,
    keep: &KeepCell<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, ApproximateError> {
    let mut most = 0.0_f64;
    for (at, cell) in cells.met(boxes) {
        stop.check()?;
        let bound = keep(at, budget, &mut |budget| {
            let mut forms = by_forms.then(|| by_pieces::ByPieces::new(source));
            let forms = forms.as_mut().map(|f| -> &mut dyn Measure<3> { f });
            cell_gap(
                &mut Certified::new(source),
                forms,
                net,
                cell,
                within,
                budget,
                stop,
            )
        })?;
        most = most.max(bound);
        if most == f64::INFINITY {
            break;
        }
    }
    Ok(most)
}

/// The certified distance of `net` from `source` at the same parameters over the net's domain,
/// cell by cell on the net's own knots: each cell's bound is within `within` where that is proved,
/// else as tight as its branch and bound comes ([`Effort::Tighten`]). Unlike [`net_bound`] no
/// cell stops at a point past `within`, so the answer is an upper bound of the whole net's gap
/// whatever it is, and the caller judges it (row PF7071). Infinite where a cell has no finite
/// bound.
///
/// `forms`, where given, bounds a cell first by the source's error forms ([`approximate_by_pieces`]); a
/// cell they leave past `within` is bounded by the interval measure too, and the lesser of the
/// two certified bounds stands. A cascade of two whole proofs, as [`by_pieces`]'s own.
///
/// # Errors
///
/// As [`net_bound`].
fn gap_by<const D: usize>(
    source: &impl SurfaceFn<D>,
    mut forms: Option<&mut dyn Measure<D>>,
    net: &NurbsSurface<D>,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, ApproximateError> {
    let mut boxes = Certified::new(source);
    let (us, vs) = (runs(net, ParamAxis::U)?, runs(net, ParamAxis::V)?);
    let mut most = 0.0_f64;
    for &(u, i) in &us {
        boxes.next_column();
        if let Some(f) = forms.as_deref_mut() {
            f.next_column();
        }
        for &(v, j) in &vs {
            stop.check()?;
            let cell = Cell {
                u,
                v,
                spans: [i, j],
            };
            let forms = forms.as_deref_mut().map(|f| -> &mut dyn Measure<D> { f });
            let bound = cell_gap(&mut boxes, forms, net, cell, within, budget, stop)?;
            if bound == f64::INFINITY {
                return Ok(bound);
            }
            most = most.max(bound);
        }
    }
    Ok(most)
}

/// The certified distance of `net` from `source` at the same parameters over the net's domain,
/// by the interval measure ([`gap_by`]).
///
/// # Errors
///
/// As [`net_bound`].
pub(crate) fn net_gap<const D: usize>(
    source: &impl SurfaceFn<D>,
    net: &NurbsSurface<D>,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, ApproximateError> {
    gap_by(source, None, net, within, budget, stop)
}

/// [`net_gap`] with the source's error forms first.
///
/// # Errors
///
/// As [`net_gap`].
pub(crate) fn net_gap_by_pieces(
    source: &impl PieceBound,
    net: &NurbsSurface<3>,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, ApproximateError> {
    let mut forms = by_pieces::ByPieces::new(source);
    gap_by(source, Some(&mut forms), net, within, budget, stop)
}

/// A run of one parameter between knots, and the net's span it lies in.
type Run = ((f64, f64), usize);

/// The runs of `net` along `axis`.
fn runs<const D: usize>(
    net: &NurbsSurface<D>,
    axis: ParamAxis,
) -> Result<Vec<Run>, ApproximateError> {
    let k = net.knot_vector(axis);
    let mut breaks: Vec<f64> = k.breakpoints().map(|(t, _)| t).collect();
    breaks.dedup();
    breaks
        .windows(2)
        .filter_map(|w| match w {
            &[a, b] => Some((a, b)),
            _ => None,
        })
        .map(|(a, b)| Ok(((a, b), k.span(a, Approach::Above)?)))
        .collect()
}

/// The search's constants, as a value so the tests can lower the cap.
#[derive(Debug, Clone, Copy)]
struct Limits {
    most: usize,
    split: f64,
}

impl Limits {
    const DEFAULT: Self = Self {
        most: MAX_CONTROL_POINTS,
        split: SPLIT,
    };
}

/// A cell measured: its bound so far, its rank (aim-independent, at least the bound), its lead
/// (the size the knots follow, at most the rank) and the two directions' terms the lead is
/// split by (a certified cell's bends, module docs), and the widest point enclosure taken in
/// it. The rank, the lead and its split are the first boxes' and [`Measure::tighten`] leaves
/// them.
#[derive(Debug)]
struct Measured {
    bound: Bound,
    rank: f64,
    lead: f64,
    eu: f64,
    ev: f64,
    width: f64,
    /// `|g|` at a point of the cell is surely past the aim and past the rounding: a proof from
    /// below, never an upper bound that more boxes might bring within the aim.
    past: bool,
    /// The branch and bound still to finish; none once the bound is final.
    open: Option<Box<Open>>,
}

/// How far a cell's branch and bound goes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Effort {
    /// Until the cell is within the aim, or surely past it (module docs).
    Decide,
    /// Until the cell is within the aim or as tight as the stopping rules allow: the bound a
    /// search reports when it stops past the aim.
    Tighten,
}

/// A cell as the measures see it: its uv and the fit's span index each way.
#[derive(Debug, Clone, Copy)]
struct Cell {
    u: (f64, f64),
    v: (f64, f64),
    spans: [usize; 2],
}

/// How a search reads its source and bounds a cell.
trait Measure<const D: usize> {
    fn domain(&self) -> Extent2d;

    /// The source's joints ([`SurfaceFn::joints`]).
    fn joints(&self, axis: ParamAxis) -> &[f64];

    /// The source's kinks ([`SurfaceFn::kinks`]).
    fn kinks(&self, axis: ParamAxis) -> &[f64];

    /// The source's kinks with one first partial ([`SurfaceFn::level_kinks`]): none for a
    /// sampled source.
    fn level_kinks(&self, _: ParamAxis) -> &[f64] {
        &[]
    }

    /// The source's seams ([`SurfaceFn::seams`]): none for a sampled source.
    fn seams(&self) -> [bool; 2] {
        [false; 2]
    }

    /// A new fit is to be measured.
    fn refitted(&mut self) {}

    /// Each cell past the aim halves its span across the direction its source bends more
    /// (the larger of its `eu` and `ev`), every such cell each round, as the pin's sampled
    /// fit splits its patches (`offset_net` with `Judge::Sampled`, row PF4513); `false`:
    /// spans are halved by rank (module docs).
    fn splits_each_past(&self) -> bool {
        false
    }

    /// [`net_bound`] moves to the next column of cells.
    fn next_column(&mut self) {}

    /// [`net_bound`] is done with a cell: nothing of it is measured again.
    fn cell_done(&mut self) {}

    /// `F(u, v)` for the grid.
    fn sample(&self, u: f64, v: f64) -> [f64; D];

    /// The aim no fit can come under, if known.
    fn floor(&self, domain: &Extent2d) -> Option<f64>;

    /// The cell's first boxes: its rank, and a bound that may still be open.
    fn cell(
        &mut self,
        fit: &NurbsSurface<D>,
        cell: Cell,
        within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Measured, ApproximateError>;

    /// The cell's branch and bound, from where it stands.
    #[allow(clippy::too_many_arguments)]
    fn tighten(
        &mut self,
        _fit: &NurbsSurface<D>,
        _cell: Cell,
        _measured: &mut Measured,
        _within: f64,
        _effort: Effort,
        _budget: &mut Budget,
        _stop: &Stop,
    ) -> Result<(), ApproximateError> {
        Ok(())
    }
}

/// Measures the cells of one fit as far as the search needs (module docs): until every one is
/// within the aim, or one is not.
fn decide<const D: usize>(
    source: &mut impl Measure<D>,
    fit: &NurbsSurface<D>,
    measured: &mut [(Cell, Measured)],
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), ApproximateError> {
    let width = measured.iter().fold(0.0_f64, |w, (_, m)| w.max(m.width));
    // Near the rounding a cell's final bound may stop the search, so every cell is measured.
    let all = NEAR_FLOOR * FLOOR_UNITS * width > within;
    if !all && measured.iter().any(|(_, m)| m.past) {
        return Ok(());
    }
    let mut order: Vec<usize> = (0..measured.len()).collect();
    if !all {
        // The largest lead first (a lead that is not positive gives the rank, as for the
        // halving), then the largest rank, then the first in order (module docs).
        let key = |k: usize| {
            measured.get(k).map_or((0.0, 0.0), |(_, m)| {
                (if m.lead > 0.0 { m.lead } else { m.rank }, m.rank)
            })
        };
        order.sort_by(|&a, &b| {
            let ((la, ra), (lb, rb)) = (key(a), key(b));
            lb.total_cmp(&la).then(rb.total_cmp(&ra)).then(a.cmp(&b))
        });
    }
    for k in order {
        let Some((cell, m)) = measured.get_mut(k) else {
            continue;
        };
        source.tighten(fit, *cell, m, within, Effort::Decide, budget, stop)?;
        // Surely past the aim, or its boxes used up: no more of them would accept this fit.
        if !all && m.bound.value() > within {
            return Ok(());
        }
    }
    Ok(())
}

/// A round whose widest point enclosure, times this and [`FLOOR_UNITS`], is past the aim
/// measures every cell to the end: the room for points inside a cell with wider enclosures
/// than its first boxes' corners.
const NEAR_FLOOR: f64 = 16.0;

/// `fit` closed across each seam of `seams` (u, then v; [`SurfaceFn::seams`]), the pin's
/// `close_seam` (`offset::construction::sheets`): each line of control points across the seam
/// closed by [`seam_ends`]. The source is closed and smooth there, so the two ends'
/// interpolants differ from each other by their own errors only; the certificate bounds the
/// closed net as any other, and a round that misses the aim refines it. A direction of fewer
/// than four points (whose ends' neighbours would be one point) is left as fitted.
///
/// # Errors
///
/// [`ApproximateError::Defect`] for a net whose points do not match its knots; those of the
/// closed net's checks.
fn close_seams<const D: usize>(
    fit: NurbsSurface<D>,
    seams: [bool; 2],
) -> Result<NurbsSurface<D>, ApproximateError> {
    if seams == [false; 2] {
        return Ok(fit);
    }
    let defect = || ApproximateError::Defect {
        why: "a net closed across its seam matches its knots",
    };
    let (nu, nv) = (fit.points().nrows(), fit.points().ncols());
    let mut points = fit.points().points().to_vec();
    for (axis, closes) in [ParamAxis::U, ParamAxis::V].into_iter().zip(seams) {
        if !closes {
            continue;
        }
        let knots = fit.knot_vector(axis);
        let (n, lines) = match axis {
            ParamAxis::U => (nu, nv),
            ParamAxis::V => (nv, nu),
        };
        if n < 4 {
            continue;
        }
        for line in 0..lines {
            let at = |i: usize| match axis {
                ParamAxis::U => i * nv + line,
                ParamAxis::V => line * nv + i,
            };
            let read = |i: usize| points.get(at(i)).copied().ok_or_else(defect);
            let ends = [read(0)?, read(1)?, read(n - 2)?, read(n - 1)?];
            let ends = seam_ends(knots.knots(), knots.degree(), ends).ok_or_else(defect)?;
            for (i, e) in [0, 1, n - 2, n - 1].into_iter().zip(ends) {
                *points.get_mut(at(i)).ok_or_else(defect)? = e;
            }
        }
    }
    Ok(fit.with_points(Net::new(nu, nv, points)?)?)
}

/// One line of control points closed across its two clamped ends, given as its first two and
/// last two points `[P0, P1, Pn-1, Pn]` on knots `k` of degree `p`: the end points take their
/// mean and the end derivatives theirs, by moving the end points and their neighbours. A
/// clamped end's derivative is `p (P1 - P0) / (k[p + 1] - k[1])` at the start and
/// `p (Pn - Pn-1) / (k[L - 1] - k[L - 1 - p])` at the end, `L` the last knot's index. `None`
/// for knots too few or an end span of no length.
pub(crate) fn seam_ends<const D: usize>(
    k: &[f64],
    p: usize,
    [p0, p1, q1, q0]: [[f64; D]; 4],
) -> Option<[[f64; D]; 4]> {
    let last = k.len().checked_sub(1)?;
    #[allow(clippy::cast_precision_loss)] // a degree of at most MAX_DEGREE
    let pf = p as f64;
    let gap = |a: usize, b: usize| match (k.get(a), k.get(b)) {
        (Some(&x), Some(&y)) if y > x => Some((y - x) / pf),
        _ => None,
    };
    let c0 = gap(1, p + 1)?;
    let c1 = gap(last.checked_sub(p + 1)?, last.checked_sub(1)?)?;
    let mut ends = [[0.0; D]; 4];
    for c in 0..D {
        let (a0, a1, b1, b0) = (*p0.get(c)?, *p1.get(c)?, *q1.get(c)?, *q0.get(c)?);
        let mid = 0.5 * (a0 + b0);
        let tangent = 0.5 * ((a1 - a0) / c0 + (b0 - b1) / c1);
        for (slot, x) in ends
            .iter_mut()
            .zip([mid, mid + tangent * c0, mid - tangent * c1, mid])
        {
            *slot.get_mut(c)? = x;
        }
    }
    Some(ends)
}

/// The search of the module docs.
fn search<const D: usize>(
    source: &mut impl Measure<D>,
    aim: &SurfaceAim,
    limits: Limits,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Approximation<D>, ApproximateError> {
    search_budgeted(source, aim, limits, None, budget, stop)?.ok_or(ApproximateError::Defect {
        why: "a search with no knot budget runs to its end",
    })
}

/// The most knots a budgeted search ([`approximate_budgeted`]) inserts in a direction for each
/// of the source's spans there (between its [`SurfaceFn::breaks`]), before it gives up at its aim:
/// the pin's `RELAX_AFTER_PER_SPAN` (`offset/construction/sheets.rs`, #33805).
pub const KNOTS_PER_FIRST_SPAN: usize = 8;

/// The least knot budget of a direction, [`KNOTS_PER_FIRST_SPAN`]'s floor: the pin's
/// `RELAX_AFTER_MIN` (#33805).
pub const LEAST_KNOT_BUDGET: usize = 256;

/// [`search`]; with `budgeted`, when to give up and the source's spans each way: `None` where it
/// does. [`GiveUp::AtKnots`] counts, at the start of a round, the knots inserted in a direction
/// (past the first fit's breaks, the ends and joints) against [`KNOTS_PER_FIRST_SPAN`] for each
/// span, never under [`LEAST_KNOT_BUDGET`], as the pin's `offset_net` with `budgeted` (#33805).
/// [`GiveUp::AtCap`] goes on past that budget, to a net of [`MAX_CAPPED_POINTS`] and as long as
/// every span past the aim can be halved within the cap. A search not given up halves only the
/// worst spans where the next round would pass the cap, and ends with its last fit.
fn search_budgeted<const D: usize>(
    source: &mut impl Measure<D>,
    aim: &SurfaceAim,
    limits: Limits,
    budgeted: Option<(GiveUp, [usize; 2])>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Approximation<D>>, ApproximateError> {
    let within = aim.within;
    if !(within.is_finite() && within > 0.0) {
        return Err(ApproximateError::Aim { within });
    }
    let (p, q) = aim.degrees;
    for degree in [p, q] {
        if degree == 0 || degree > MAX_DEGREE {
            return Err(ApproximateError::Degree { degree });
        }
    }
    let domain = source.domain();
    let (ulo, uhi, vlo, vhi) = (
        domain.x_min(),
        domain.x_max(),
        domain.y_min(),
        domain.y_max(),
    );
    if !([ulo, uhi, vlo, vhi].iter().all(|x| x.is_finite()) && ulo < uhi && vlo < vhi) {
        return Err(ApproximateError::Domain);
    }
    if limits.most < (p + 1) * (q + 1) {
        return Err(ApproximateError::Defect {
            why: "the cap holds one cell",
        });
    }
    let floor = source.floor(&domain);
    let (ju, jv) = (
        source.joints(ParamAxis::U).to_vec(),
        source.joints(ParamAxis::V).to_vec(),
    );
    let (xu, xv) = (
        source.kinks(ParamAxis::U).to_vec(),
        source.kinks(ParamAxis::V).to_vec(),
    );
    let seams = source.seams();
    let level = [ParamAxis::U, ParamAxis::V].map(|a| source.level_kinks(a).to_vec());
    // One cell between each two neighbouring joints (module docs).
    let mut bu = seeded(ulo, uhi, &ju);
    let mut bv = seeded(vlo, vhi, &jv);
    // A source with joints may also take up to `MAX_SPANS` spans each way (module docs).
    let jointed = !(ju.is_empty() && jv.is_empty());
    let within_cap = |pu: usize, pv: usize, su: usize, sv: usize| {
        pu.saturating_mul(pv) <= limits.most || (jointed && su <= MAX_SPANS && sv <= MAX_SPANS)
    };
    let mut fits = 0_usize;
    let each_past = source.splits_each_past();
    // the knots each direction may take past its first breaks before a budgeted search gives
    // up at the aim (the pin's `allowed`)
    let allowed = budgeted.map(|(_, spans)| {
        spans.map(|n| {
            n.saturating_mul(KNOTS_PER_FIRST_SPAN)
                .max(LEAST_KNOT_BUDGET)
        })
    });
    let to_cap = matches!(budgeted, Some((GiveUp::AtCap, _)));
    let (first_u, first_v) = (bu.len(), bv.len());
    let past_knots = |bu: &[f64], bv: &[f64]| {
        allowed.is_some_and(|[au, av]| {
            bu.len().saturating_sub(first_u) > au || bv.len().saturating_sub(first_v) > av
        })
    };
    loop {
        stop.check()?;
        if !to_cap && past_knots(&bu, &bv) {
            return Ok(None);
        }
        let ku = KnotVector::new(p, knots_of(&bu, p, &ju, &xu))?;
        let kv = KnotVector::new(q, knots_of(&bv, q, &jv, &xv))?;
        let (Some(gu), Some(gv)) = (greville(&ku), greville(&kv)) else {
            return Err(ApproximateError::RunsIn);
        };
        budget.charge((gu.len() * gv.len()) as u64)?;
        let mut grid = Vec::with_capacity(gu.len() * gv.len());
        for &u in &gu {
            for &v in &gv {
                let x = source.sample(u, v);
                if !x.iter().all(|c| c.is_finite()) {
                    return Err(ApproximateError::SourceNotFinite { u, v });
                }
                grid.push(x);
            }
        }
        let grid = Net::new(gu.len(), gv.len(), grid)?;
        let fit = close_seams(
            interpolate_level(&grid, [&ku, &kv], [&gu, &gv], &level)?,
            seams,
        )?;
        fits += 1;

        source.refitted();
        let (nu, nv) = (bu.len() - 1, bv.len() - 1);
        let mut measured = Vec::with_capacity(nu * nv);
        for wu in bu.windows(2) {
            let &[a, b] = wu else { continue };
            let i = ku.span(a, Approach::Above)?;
            for wv in bv.windows(2) {
                let &[c, d] = wv else { continue };
                let j = kv.span(c, Approach::Above)?;
                let cell = Cell {
                    u: (a, b),
                    v: (c, d),
                    spans: [i, j],
                };
                measured.push((cell, source.cell(&fit, cell, within, budget, stop)?));
            }
        }
        decide(source, &fit, &mut measured, within, budget, stop)?;
        // The cells left open are measured to the end, so the bounds a search reports past the
        // aim are those of the full branch and bound.
        let mut done = |ended,
                        measured: &mut Vec<(Cell, Measured)>,
                        budget: &mut Budget|
         -> Result<Approximation<D>, ApproximateError> {
            for (c, m) in measured.iter_mut() {
                source.tighten(&fit, *c, m, within, Effort::Tighten, budget, stop)?;
            }
            let mut cells = Vec::with_capacity(measured.len());
            let mut largest: Option<Bound> = None;
            for (c, m) in measured.iter() {
                let uv = Extent2d::from_bounds(c.u.0, c.v.0, c.u.1, c.v.1).ok_or(
                    ApproximateError::Defect {
                        why: "the breaks of the search increase strictly",
                    },
                )?;
                cells.push(CellBound { uv, bound: m.bound });
                if largest.is_none_or(|l| m.bound.value() > l.value()) {
                    largest = Some(m.bound);
                }
            }
            Ok(Approximation {
                surface: fit.clone(),
                cells,
                bound: largest.ok_or(ApproximateError::Defect {
                    why: "a fit has at least one cell",
                })?,
                fits,
                ended,
            })
        };
        if measured.iter().all(|(_, m)| m.bound.value() <= within) {
            return done(Ended::Within, &mut measured, budget).map(Some);
        }
        let at_rounding = measured.iter().any(|(_, m)| {
            m.bound.is_certified()
                && m.bound.value() > within
                && m.bound.value() <= FLOOR_UNITS * m.width
        });
        if floor.is_some_and(|f| f > within) || at_rounding {
            return done(Ended::Floor, &mut measured, budget).map(Some);
        }
        // The spans' ranks, each the largest share of a cell's lead over its column (u) or row
        // (v); a cell whose lead is not positive gives its rank instead.
        let mut ru = vec![0.0_f64; nu];
        let mut rv = vec![0.0_f64; nv];
        for (k, (_, m)) in measured.iter().enumerate() {
            let (su, sv) = if each_past {
                // the pin's sampled rule: every cell past the aim ranks, in the direction it
                // bends more, by its bound, so the cap's cut takes the worst first
                let past = if m.bound.value() > within {
                    m.bound.value()
                } else {
                    0.0
                };
                if m.eu >= m.ev {
                    (past, 0.0)
                } else {
                    (0.0, past)
                }
            } else {
                let lead = if m.lead > 0.0 { m.lead } else { m.rank };
                shares(lead, m.eu, m.ev)
            };
            if let Some(r) = ru.get_mut(k / nv) {
                *r = r.max(su);
            }
            if let Some(r) = rv.get_mut(k % nv) {
                *r = r.max(sv);
            }
        }
        let top = ru.iter().chain(&rv).fold(0.0_f64, |m, &r| m.max(r));
        let halved =
            |joints: &[f64], breaks: &[f64], ranks: &[f64], cut: f64| -> Option<Vec<f64>> {
                let mut next = Vec::with_capacity(2 * breaks.len());
                for (w, &r) in breaks.windows(2).zip(ranks) {
                    let &[a, b] = w else { continue };
                    next.push(a);
                    if r > 0.0 && r >= cut {
                        next.push(joint_in(joints, a, b).or_else(|| middle(a, b))?);
                    }
                }
                next.push(*breaks.last()?);
                Some(next)
            };
        // The cut moves halfway to the top while the knots would pass the cap; the pin's
        // sampled rule starts it at every positive rank.
        let mut cut = if each_past {
            f64::MIN_POSITIVE
        } else {
            limits.split * top
        };
        let mut cut_moved = false;
        let (nbu, nbv) = loop {
            let (Some(nbu), Some(nbv)) = (halved(&ju, &bu, &ru, cut), halved(&jv, &bv, &rv, cut))
            else {
                return done(Ended::NoRoom, &mut measured, budget).map(Some);
            };
            let points = |b: &[f64], p, joints: &[f64], kinks: &[f64]| {
                knots_of(b, p, joints, kinks).len() - p - 1
            };
            let (pu, pv) = (points(&nbu, p, &ju, &xu), points(&nbv, q, &jv, &xv));
            if within_cap(pu, pv, nbu.len() - 1, nbv.len() - 1) {
                if to_cap
                    && past_knots(&nbu, &nbv)
                    && (cut_moved || pu.saturating_mul(pv) > MAX_CAPPED_POINTS)
                {
                    return Ok(None);
                }
                break (nbu, nbv);
            }
            let next = 0.5 * cut + 0.5 * top;
            if cut >= top {
                if to_cap && past_knots(&bu, &bv) {
                    return Ok(None);
                }
                return done(Ended::Cap, &mut measured, budget).map(Some);
            }
            cut = if next > cut { next.min(top) } else { top };
            cut_moved = true;
        };
        if nbu.len() == bu.len() && nbv.len() == bv.len() {
            return Err(ApproximateError::Defect {
                why: "a cell past the aim has a positive rank, so a span is halved",
            });
        }
        bu = nbu;
        bv = nbv;
    }
}

/// A rank split between the directions as `eu` and `ev` are: `(rank, rank)` when either is
/// NaN, all of it to an infinite term, half each when both are zero.
fn shares(rank: f64, eu: f64, ev: f64) -> (f64, f64) {
    let part = |f: f64| if f == 0.0 { 0.0 } else { rank * f };
    if eu.is_nan() || ev.is_nan() {
        return (rank, rank);
    }
    let s = eu + ev;
    if s.is_infinite() {
        return (
            part(f64::from(u8::from(eu.is_infinite()))),
            part(f64::from(u8::from(ev.is_infinite()))),
        );
    }
    if s > 0.0 {
        (part(eu / s), part(ev / s))
    } else {
        (0.5 * rank, 0.5 * rank)
    }
}

/// The middle of `[a, b]`, `None` when it is not strictly inside.
fn middle(a: f64, b: f64) -> Option<f64> {
    let m = 0.5 * a + 0.5 * b;
    (a < m && m < b).then_some(m)
}

/// The joint strictly inside `(a, b)` nearest its middle, the first of two as near.
fn joint_in(joints: &[f64], a: f64, b: f64) -> Option<f64> {
    let m = 0.5 * a + 0.5 * b;
    joints
        .iter()
        .copied()
        .filter(|&t| a < t && t < b)
        .min_by(|s, t| (s - m).abs().total_cmp(&(t - m).abs()))
}

/// The breaks of the first fit over `[lo, hi]`: the ends and every joint strictly between
/// them, in order (module docs).
fn seeded(lo: f64, hi: f64, joints: &[f64]) -> Vec<f64> {
    let mut b = Vec::with_capacity(joints.len() + 2);
    b.push(lo);
    b.extend(joints.iter().copied().filter(|&t| lo < t && t < hi));
    b.push(hi);
    b
}

/// The clamped knots of degree `p` on `breaks`: the ends `p + 1` times, an interior break
/// `p` times at a kink, `p - 1` times (at least once) at another joint, once elsewhere.
fn knots_of(breaks: &[f64], p: usize, joints: &[f64], kinks: &[f64]) -> Vec<f64> {
    let mut knots = Vec::with_capacity(breaks.len() + 2 * p);
    if let (Some(&lo), Some(&hi)) = (breaks.first(), breaks.last()) {
        knots.extend(core::iter::repeat_n(lo, p + 1));
        for &b in breaks.iter().skip(1).take(breaks.len().saturating_sub(2)) {
            let has = |at: &[f64]| at.binary_search_by(|t| t.total_cmp(&b)).is_ok();
            let times = if has(kinks) {
                p
            } else if has(joints) {
                p.saturating_sub(1).max(1)
            } else {
                1
            };
            knots.extend(core::iter::repeat_n(b, times));
        }
        knots.extend(core::iter::repeat_n(hi, p + 1));
    }
    knots
}

/// The Greville points of a clamped knot vector, `(t[i + 1] + ... + t[i + p]) / p`, the ends
/// set to the domain's exactly, and so a knot taken `p` times: the mean of equal knots may be a
/// rounding off them, and the fit asks for its knot by value ([`interpolate_level`]; row
/// PF12559). `None` unless they increase strictly.
fn greville(k: &KnotVector) -> Option<Vec<f64>> {
    let p = k.degree();
    let t = k.knots();
    let n = k.point_count();
    let (lo, hi) = k.ends();
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let g = if i == 0 {
            lo
        } else if i + 1 == n {
            hi
        } else {
            let own = t.get(i + 1..=i + p)?;
            match (own.first(), own.last()) {
                (Some(first), Some(last)) if first == last => *first,
                _ => own.iter().sum::<f64>() / p as f64,
            }
        };
        if out.last().is_some_and(|&l| l >= g) {
            return None;
        }
        out.push(g);
    }
    Some(out)
}

// ---------------------------------------------------------------- certified

/// The certified measure: the branch and bound over a [`SurfaceFn`].
struct Certified<'a, S, const D: usize> {
    source: &'a S,
    cuts: [Vec<f64>; 2],
    /// What each box of this round took from the source ([`Taken`]), by the box's ends, and
    /// each of the last round's not met yet in this one: a box the search meets again (its
    /// cell's knots unchanged) takes it from there. It is the source's alone, whatever the
    /// fit. A box not met in a round is in a cell since cut, and is dropped.
    taken: BTreeMap<[u64; 4], Taken<D>>,
    last: BTreeMap<[u64; 4], Taken<D>>,
    /// The source at each point [`Self::at_point`] read this round, by the point's bits, and
    /// each of the last round's not met yet in this one: neighbouring cells share their
    /// corners, and a refit keeps most knots. The source's alone, as [`Self::taken`] is; the
    /// fit's point there is kept beside it for the fit it was read on ([`Point`]).
    points: HashMap<[u64; 2], Point<D>>,
    points_last: HashMap<[u64; 2], Point<D>>,
    /// The fit [`Self::at_point`] reads now: a [`Point`]'s fit point read on an earlier one is
    /// not used.
    fit_count: u64,
}

/// What [`Certified::at_point`] read at a point: the source there and, where it was read on
/// the fit numbered `fit` ([`Certified::fit_count`]), that fit's point.
#[derive(Debug, Clone, Copy)]
struct Point<const D: usize> {
    source: [Ivl; D],
    fit: Option<(u64, [Ivl; D])>,
}

impl<'a, S: SurfaceFn<D>, const D: usize> Certified<'a, S, D> {
    fn new(source: &'a S) -> Self {
        let domain = source.domain();
        let cut = |axis, lo: f64, hi: f64| {
            let mut c: Vec<f64> = source
                .breaks(axis)
                .iter()
                .copied()
                .filter(|&b| lo < b && b < hi)
                .collect();
            c.sort_by(f64::total_cmp);
            c.dedup();
            c
        };
        Self {
            source,
            taken: BTreeMap::new(),
            last: BTreeMap::new(),
            points: HashMap::new(),
            points_last: HashMap::new(),
            fit_count: 0,
            cuts: [
                cut(ParamAxis::U, domain.x_min(), domain.x_max()),
                cut(ParamAxis::V, domain.y_min(), domain.y_max()),
            ],
        }
    }

    /// The points read so far become the last round's ([`Self::points`]).
    fn next_points(&mut self) {
        self.points_last = core::mem::take(&mut self.points);
    }

    /// `|F - S|` enclosed at a point of a cell. `F` there is read once ([`Self::points`]): the
    /// same bits whichever cell or round asks. `S` there is read once per fit, on the piece the
    /// knot vectors give the point ([`KnotVector::span`], from above): the same bits whichever
    /// cell asks, so the cells that share a corner share its read (SD296). The fit is
    /// continuous, so on a knot line each piece's point is the fit's, and its enclosure holds
    /// it: the cell's own piece is not needed for the bound to hold.
    fn at_point(
        &mut self,
        fit: &NurbsSurface<D>,
        (u, v): (f64, f64),
        budget: &mut Budget,
    ) -> Result<Ivl, ApproximateError> {
        budget.charge(1)?;
        let key = [u.to_bits(), v.to_bits()];
        let (iu, iv) = (Ivl::from(u), Ivl::from(v));
        let source = self.source;
        let now = self.fit_count;
        let at = match self.points.entry(key) {
            HashEntry::Occupied(e) => e.into_mut(),
            HashEntry::Vacant(e) => {
                e.insert(self.points_last.remove(&key).unwrap_or_else(|| Point {
                    source: source.eval(iu, iv),
                    fit: None,
                }))
            }
        };
        let f = at.source;
        let s = match at.fit {
            Some((n, s)) if n == now => s,
            _ => {
                let spans = [
                    fit.knot_vector(ParamAxis::U).span(u, Approach::Above)?,
                    fit.knot_vector(ParamAxis::V).span(v, Approach::Above)?,
                ];
                let s = fit
                    .partials_over_piece::<0>(spans, [iu, iv], About::Origin)?
                    .point();
                at.fit = Some((now, s));
                s
            }
        };
        let mut g = f;
        for (x, y) in g.iter_mut().zip(s) {
            *x = *x - y;
        }
        Ok(norm(g))
    }

    /// A box's bound from the enclosures over it, at its centre, and of `|g|` at its corners.
    /// Past `need` (and within [`REACH`] of it, or however far past it where `any_reach`),
    /// the Taylor form from the source's deep enclosures is met with the first unless
    /// `tight`, the parent's outcome, is [`Tight::Failed`] (module docs).
    #[allow(clippy::too_many_arguments)]
    fn over_box(
        &mut self,
        fit: &NurbsSurface<D>,
        spans: [usize; 2],
        (a, b, c, d): (f64, f64, f64, f64),
        corners: [Ivl; 4],
        need: f64,
        tight: Tight,
        any_reach: bool,
        budget: &mut Budget,
    ) -> Result<Piece, ApproximateError> {
        budget.charge(2)?;
        let (u, v) = (Ivl::new(a, b), Ivl::new(c, d));
        let (mu, mv) = (
            (0.5 * a + 0.5 * b).clamp(a, b),
            (0.5 * c + 0.5 * d).clamp(c, d),
        );
        // Between two neighbouring floats the centre rounds to an end, which may be a break of
        // the source: the partials there can be the next piece's, so no form is centred on it.
        let inside = a < mu && mu < b && c < mv && mv < d;
        let (cu, cv) = (Ivl::from(mu), Ivl::from(mv));
        let key = [a.to_bits(), b.to_bits(), c.to_bits(), d.to_bits()];
        let source = self.source;
        let taken = match self.taken.entry(key) {
            Entry::Occupied(e) => e.into_mut(),
            Entry::Vacant(e) => {
                let t = if let Some(t) = self.last.remove(&key) {
                    t
                } else {
                    // A first box (need 0) takes the deep enclosures below whatever its
                    // cheaper bound, where they are not costly, and a half of a box they
                    // helped is likely to take them too; a source whose deep ones serve
                    // for its cheaper ones (`SurfaceFn::deep_serves_partials`) then gives
                    // both from the deep evaluations alone, and whether the box meets the
                    // deep form is decided below as before. perf: a half that closes on
                    // the cheaper bound evaluates the deeper jet for nothing; measured
                    // cheaper or level on every path sweep tried (release, op alone: SD25
                    // 1080.8M without the path's deep jets, 756.6M with them; no case slower).
                    let at_once = (need == 0.0 || tight == Tight::Helped)
                        && !source.deep_is_costly()
                        && source.deep_serves_partials();
                    match at_once.then(|| source.partials_over_deep(u, v)).flatten() {
                        Some(over) => {
                            budget.charge(2)?;
                            let at = source.partials_over(cu, cv);
                            Taken {
                                over: lower(&over),
                                at: lower(&at),
                                deep: Some(Box::new(Deep { at, over })),
                            }
                        }
                        None => Taken {
                            over: source.partials_over(u, v),
                            at: source.partials_at(mu, mv),
                            deep: None,
                        },
                    }
                };
                e.insert(t)
            }
        };
        let (f, fm) = (taken.over, taken.at);
        // The fit's partials over the box and at its centre, to order 4 (the deep form's
        // too), from one expansion at the centre where it is the box's own middle.
        let jets = fit_jets(fit, spans, [u, v], [mu, mv])?;
        let s = match &jets {
            Some((over, _)) => lower(over),
            None => fit.partials_over_piece::<3>(spans, [u, v], About::Origin)?,
        };
        let sm = match &jets {
            Some((_, at)) => lower(at),
            None => fit.partials_over_piece::<2>(spans, [cu, cv], About::Origin)?,
        };
        let diff = |f: Option<[Ivl; D]>, s: Option<[Ivl; D]>| -> [Ivl; D] {
            let (Some(f), Some(s)) = (f, s) else {
                return [Ivl::whole(); D];
            };
            let mut g = f;
            for (x, y) in g.iter_mut().zip(s) {
                *x = *x - y;
            }
            g
        };
        let gm = |i, j| diff(fm.get(i, j), sm.get(i, j));
        let hu = (Ivl::from(b) - Ivl::from(a)).hi;
        let hv = (Ivl::from(d) - Ivl::from(c)).hi;
        let (du, dv) = (u - cu, v - cv);
        // The bound from the enclosures of `g` over the box.
        let bound_of = |gj: &SurfaceJet<[Ivl; D], 3>| {
            let g = |i, j| gj.get(i, j).unwrap_or([Ivl::whole(); D]);
            // The mean-value form about the centre, met with the enclosure over the box.
            let centred = |over: [Ivl; D], at: [Ivl; D], by_u: [Ivl; D], by_v: [Ivl; D]| {
                let mut out = over;
                if !inside {
                    return out;
                }
                for (k, o) in out.iter_mut().enumerate() {
                    let (Some(&m), Some(&x), Some(&y)) = (at.get(k), by_u.get(k), by_v.get(k))
                    else {
                        continue;
                    };
                    *o = o.narrowed(m + x * du + y * dv);
                }
                out
            };
            let guu = centred(g(2, 0), gm(2, 0), g(3, 0), g(2, 1));
            let gvv = centred(g(0, 2), gm(0, 2), g(1, 2), g(0, 3));
            let guv = g(1, 1);
            let gu = centred(g(1, 0), gm(1, 0), guu, guv);
            let gv = centred(g(0, 1), gm(0, 1), guv, gvv);
            let g0 = centred(g(0, 0), gm(0, 0), gu, gv);
            box_bound([g0, gu, gv, guu, gvv], corners, hu, hv)
        };
        let mut out = bound_of(&SurfaceJet::from_fn(|i, j| diff(f.get(i, j), s.get(i, j))));
        let mut tight = tight;
        let in_reach = any_reach
            || if source.deep_is_costly() {
                out.0 <= COSTLY_REACH * need
            } else {
                need == 0.0 || out.0 <= REACH * need
            };
        if out.0 > need && tight != Tight::Failed && in_reach {
            if taken.deep.is_none() {
                taken.deep = source.partials_over_deep(u, v).map(|over| {
                    Box::new(Deep {
                        at: source.partials_over(cu, cv),
                        over,
                    })
                });
                if taken.deep.is_some() {
                    budget.charge(2)?;
                }
            }
            if let Some(t) = taken.deep.as_deref() {
                let (s_at, s_over) = match jets {
                    Some((over, at)) => (lower(&at), over),
                    None => (
                        fit.partials_over_piece::<3>(spans, [cu, cv], About::Origin)?,
                        fit.partials_over_piece::<4>(spans, [u, v], About::Origin)?,
                    ),
                };
                let form = inside.then(|| g_taylor(t, &s_at, &s_over, du, dv));
                let met = SurfaceJet::from_fn(|i, j| {
                    let mut m = diff(f.get(i, j), s.get(i, j));
                    let others = [
                        diff(t.over.get(i, j), s_over.get(i, j)),
                        form.as_ref()
                            .and_then(|f| f.get(i, j))
                            .unwrap_or([Ivl::whole(); D]),
                    ];
                    for o in others {
                        for (m, y) in m.iter_mut().zip(o) {
                            *m = m.narrowed(y);
                        }
                    }
                    m
                });
                let was = out.0;
                out = bound_of(&met);
                tight = if out.0 <= TIGHTEN * was {
                    Tight::Helped
                } else {
                    Tight::Failed
                };
            } else if any_reach {
                tight = Tight::Absent;
            }
        }
        let (upper, eu, ev) = out;
        // The bends (module docs): the bound's terms met with the centre's in a mean.
        let at_centre = |h: f64, d2: [Ivl; D]| round_up(round_up(h * h) * norm(d2).mag() / 8.0);
        let bend = (
            (eu * at_centre(hu, gm(2, 0))).sqrt(),
            (ev * at_centre(hv, gm(0, 2))).sqrt(),
        );
        Ok(Piece {
            u: (a, b),
            v: (c, d),
            g: corners,
            upper,
            eu,
            ev,
            bend,
            tight,
        })
    }
}

/// The fit's partials to order 4 over the box `uv` and at its centre `m`, from one
/// [`NurbsSurface::expansion`] about the origin, where `m` is the box's own middle
/// (`Ivl::mid`, which the expansion is taken at) and the box is not one point wide on a
/// side: `None` elsewhere, and where the expansion is refused, for the caller to ask each
/// enclosure as before.
///
/// Bit for bit [`NurbsSurface::partials_over_piece`] over the box and at `m`, to any lower
/// order: over the box the expansion is that enclosure's (its doc); at `m` a partial is the
/// homogeneous one at `m` with no Taylor term, summed along `u` first as the point's own
/// enclosure sums it (a box wide on both sides does too), and every partial of a lower
/// order, and its quotient, reads only the lower orders. Errors in the order the two would
/// give them (the weights over the box, then at `m`).
///
/// **Cost.** One expansion where there were two (four where the deep form is taken).
#[allow(
    clippy::type_complexity,
    reason = "the two enclosures, as over_box reads them"
)]
fn fit_jets<const D: usize>(
    fit: &NurbsSurface<D>,
    spans: [usize; 2],
    [u, v]: [Ivl; 2],
    [mu, mv]: [f64; 2],
) -> Result<Option<(SurfaceJet<[Ivl; D], 4>, SurfaceJet<[Ivl; D], 4>)>, NurbsSurfaceError> {
    let own = u.lo < u.hi && v.lo < v.hi && u.mid() == mu && v.mid() == mv;
    let Some(e) = own
        .then(|| fit.expansion::<4>(spans, [u, v], About::Origin).ok())
        .flatten()
    else {
        return Ok(None);
    };
    let over = e.partials_over([u, v])?;
    let at = e.partials_over([Ivl::from(mu), Ivl::from(mv)])?;
    Ok(Some((over, at)))
}

/// The partials of `j` to order `M`, `M <= N`.
fn lower<const D: usize, const N: usize, const M: usize>(
    j: &SurfaceJet<[Ivl; D], N>,
) -> SurfaceJet<[Ivl; D], M> {
    SurfaceJet::from_fn(|a, b| j.get(a, b).unwrap_or([Ivl::whole(); D]))
}

/// A box that took the source's deep enclosures ([`SurfaceFn::partials_over_deep`]) and
/// whose bound did not fall to this fraction of the cheaper enclosures' is
/// [`Tight::Failed`]: its halves do not take them.
const TIGHTEN: f64 = 0.5;

/// A box whose bound from the cheaper enclosures is past this multiple of what the search
/// needs does not take [`SurfaceFn::partials_over_deep`] (the first boxes, which need 0, always
/// do): it will be halved whatever they give (research 75 §13.79b).
const REACH: f64 = 64.0;

/// [`REACH`] where the deep enclosures are costly ([`SurfaceFn::deep_is_costly`]): the largest
/// tried at which no fit that closed without them costs more (88 "PF655 as built").
const COSTLY_REACH: f64 = 8.0;

/// What a box took from the source, which a box met again after a refit takes again with the
/// new fit's: [`SurfaceFn::partials_over`] over it, [`SurfaceFn::partials_at`] its centre and,
/// where it asked, [`Deep`].
struct Taken<const D: usize> {
    over: SurfaceJet<[Ivl; D], 3>,
    at: SurfaceJet<[Ivl; D], 2>,
    deep: Option<Box<Deep<D>>>,
}

/// [`SurfaceFn::partials_over`] at a box's centre and [`SurfaceFn::partials_over_deep`] over
/// the box.
struct Deep<const D: usize> {
    at: SurfaceJet<[Ivl; D], 3>,
    over: SurfaceJet<[Ivl; D], 4>,
}

/// The total order of [`g_taylor`]'s forms.
const TAYLOR: usize = 4;

/// The partials of `g = F - S` to total order 3 over the box `centre + (du, dv)`, as the
/// Taylor form of `g` about the centre with the fit subtracted term by term: the terms below
/// order [`TAYLOR`] are `F`'s and `S`'s partials at the centre, differenced before they meet
/// the box, and those of order `TAYLOR` the differences of their partials over the box. A
/// fit that matches `F`'s low-order terms cancels them exactly, so the form is `O(h^(4-a-b))`
/// wide for the partial `(a, b)` whatever the size of `F`'s own partials (research 75
/// §13.79b).
fn g_taylor<const D: usize>(
    t: &Deep<D>,
    s_at: &SurfaceJet<[Ivl; D], 3>,
    s_over: &SurfaceJet<[Ivl; D], 4>,
    du: Ivl,
    dv: Ivl,
) -> SurfaceJet<[Ivl; D], 3> {
    let fact = |i: usize, j: usize| Ivl::from(falling(i, i) * falling(j, j));
    let coef = |i: usize, j: usize, k: usize| -> Ivl {
        let (f, s) = if i + j < TAYLOR {
            (t.at.get(i, j), s_at.get(i, j))
        } else {
            (t.over.get(i, j), s_over.get(i, j))
        };
        match (
            f.and_then(|f| f.get(k).copied()),
            s.and_then(|s| s.get(k).copied()),
        ) {
            (Some(f), Some(s)) => (f - s) / fact(i, j),
            _ => Ivl::whole(),
        }
    };
    let (pu, pv) = (powers(du), powers(dv));
    let pow = |p: &[Ivl; TAYLOR + 1], k: usize| p.get(k).copied().unwrap_or_else(Ivl::whole);
    SurfaceJet::from_fn(|a, b| {
        let mut out = [Ivl::whole(); D];
        for (k, o) in out.iter_mut().enumerate() {
            let mut sum = Ivl::from(0.0);
            for i in a..=TAYLOR {
                for j in b..=TAYLOR.saturating_sub(i) {
                    let f = Ivl::from(falling(i, a) * falling(j, b));
                    sum = sum + coef(i, j, k) * f * pow(&pu, i - a) * pow(&pv, j - b);
                }
            }
            *o = sum;
        }
        out
    })
}

/// `d^k` for `k <= TAYLOR`, the even powers squares (not below zero).
fn powers(d: Ivl) -> [Ivl; TAYLOR + 1] {
    let mut p = [Ivl::from(1.0); TAYLOR + 1];
    for k in 1..=TAYLOR {
        let next = if k % 2 == 0 {
            p.get(k / 2).map_or_else(Ivl::whole, |h| h.sqr())
        } else {
            p.get(k - 1).map_or_else(Ivl::whole, |&h| h * d)
        };
        if let Some(slot) = p.get_mut(k) {
            *slot = next;
        }
    }
    p
}

/// `i! / (i - a)!`, exact for the small orders here.
fn falling(i: usize, a: usize) -> f64 {
    (i + 1 - a..=i).fold(1.0, |acc, k| acc * k as f64)
}

/// The bound of `|g|` over a box of widths `hu`, `hv` from the enclosures of `g`, `g_u`,
/// `g_v`, `g_uu`, `g_vv` over it and of `|g|` at its corners: the chord bound on `g`, the same
/// on `q = |g|^2`, and the direct enclosure, the smallest (infinite where none is finite); and
/// the two second-derivative terms of the first, `hu^2 / 8 sup |g_uu|` and its `v` twin.
fn box_bound<const D: usize>(
    [g, gu, gv, guu, gvv]: [[Ivl; D]; 5],
    corners: [Ivl; 4],
    hu: f64,
    hv: f64,
) -> (f64, f64, f64) {
    let corner = corners.iter().fold(0.0_f64, |m, c| m.max(c.mag()));
    let term = |h: f64, d2: f64| round_up(round_up(h * h) * d2 / 8.0);
    let eu = term(hu, norm(guu).mag());
    let ev = term(hv, norm(gvv).mag());
    let by_g = round_up(round_up(corner + eu) + ev);
    // q'' along one direction: 2 (|g'|^2 + g . g'').
    let q2 = |d1: [Ivl; D], d2: [Ivl; D]| -> f64 {
        let mut s = Ivl::from(0.0);
        for k in 0..D {
            let (Some(&a), Some(&x), Some(&y)) = (d1.get(k), g.get(k), d2.get(k)) else {
                return f64::INFINITY;
            };
            s = s + a * a + x * y;
        }
        (Ivl::from(2.0) * s).mag()
    };
    let qb = round_up(
        round_up(round_up(corner * corner) + term(hu, q2(gu, guu))) + term(hv, q2(gv, gvv)),
    );
    let by_q = round_up(qb.sqrt());
    let direct = norm(g).mag();
    let b = [by_g, by_q, direct]
        .into_iter()
        .filter(|x| !x.is_nan())
        .fold(f64::INFINITY, f64::min);
    (b, eu, ev)
}

/// A box of the branch and bound: its uv, `|g|` at its corners (`(a, c)`, `(b, c)`, `(a, d)`,
/// `(b, d)`), its bound, the bound's two second-derivative terms, and its two bends (module
/// docs), which split a cell's rank.
#[derive(Debug, Clone, Copy)]
struct Piece {
    u: (f64, f64),
    v: (f64, f64),
    g: [Ivl; 4],
    upper: f64,
    eu: f64,
    ev: f64,
    bend: (f64, f64),
    tight: Tight,
}

/// A cell's branch and bound between two steps: its boxes, and what its points so far gave.
#[derive(Debug)]
struct Open {
    heap: BinaryHeap<Piece>,
    pieces: usize,
    /// The largest upper end of `|g|` at a point.
    largest: f64,
    /// The largest lower end: `sup |g|` is at least it.
    least: f64,
}

/// What the source's tighter enclosures did for a box, which its halves inherit.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Tight {
    /// Not taken, here or above.
    Untried,
    /// Taken, and brought the bound to [`TIGHTEN`] of the cheaper or below.
    Helped,
    /// Taken, and left the bound above [`TIGHTEN`] of the cheaper: the halves do not take
    /// them.
    Failed,
    /// Asked for, and the source had none for this box: the halves may still ask, as an
    /// untried box's do.
    Absent,
}

impl PartialEq for Piece {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}

impl Eq for Piece {}

impl PartialOrd for Piece {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

/// The largest bound first, then the lowest `u`, then the lowest `v`: a total order, so the
/// search is the same on every run.
impl Ord for Piece {
    fn cmp(&self, o: &Self) -> Ordering {
        self.upper
            .total_cmp(&o.upper)
            .then_with(|| o.u.0.total_cmp(&self.u.0))
            .then_with(|| o.v.0.total_cmp(&self.v.0))
    }
}

impl<S: SurfaceFn<D>, const D: usize> Measure<D> for Certified<'_, S, D> {
    fn domain(&self) -> Extent2d {
        self.source.domain()
    }

    fn joints(&self, axis: ParamAxis) -> &[f64] {
        self.source.joints(axis)
    }

    fn kinks(&self, axis: ParamAxis) -> &[f64] {
        self.source.kinks(axis)
    }

    fn level_kinks(&self, axis: ParamAxis) -> &[f64] {
        self.source.level_kinks(axis)
    }

    fn seams(&self) -> [bool; 2] {
        self.source.seams()
    }

    fn refitted(&mut self) {
        self.last = core::mem::take(&mut self.taken);
        self.next_points();
        self.fit_count += 1;
    }

    /// A column's points are its neighbour's corners: two columns kept.
    fn next_column(&mut self) {
        self.next_points();
    }

    /// A box is a cell's alone here: nothing is measured again.
    fn cell_done(&mut self) {
        self.taken.clear();
    }

    fn sample(&self, u: f64, v: f64) -> [f64; D] {
        self.source.eval(u, v)
    }

    /// Half the widest of the source's enclosures at the domain's corners: the fit
    /// interpolates there, and `g = F - S` is at least as wide as `F` in every coordinate.
    fn floor(&self, domain: &Extent2d) -> Option<f64> {
        let corners = [
            (domain.x_min(), domain.y_min()),
            (domain.x_max(), domain.y_min()),
            (domain.x_min(), domain.y_max()),
            (domain.x_max(), domain.y_max()),
        ];
        Some(corners.iter().fold(0.0_f64, |m, &(u, v)| {
            self.source
                .eval(Ivl::from(u), Ivl::from(v))
                .iter()
                .fold(m, |m, x| m.max(0.5 * (x.hi - x.lo)))
        }))
    }

    fn cell(
        &mut self,
        fit: &NurbsSurface<D>,
        cell: Cell,
        within: f64,
        budget: &mut Budget,
        _stop: &Stop,
    ) -> Result<Measured, ApproximateError> {
        let [cu, cv] = &self.cuts;
        let line = |(lo, hi): (f64, f64), cuts: &[f64]| {
            let mut t = vec![lo];
            t.extend(cuts.iter().copied().filter(|&c| lo < c && c < hi));
            t.push(hi);
            t
        };
        let us = line(cell.u, cu);
        let vs = line(cell.v, cv);
        let mut nodes = Vec::with_capacity(us.len() * vs.len());
        for &u in &us {
            for &v in &vs {
                nodes.push(self.at_point(fit, (u, v), budget)?);
            }
        }
        let node = |k: usize, l: usize| nodes.get(k * vs.len() + l).copied();
        let largest = nodes.iter().fold(0.0_f64, |m, g| m.max(g.mag()));
        let width = nodes.iter().fold(0.0_f64, |m, g| m.max(g.hi - g.lo));
        let least = nodes.iter().fold(0.0_f64, |m, g| m.max(g.lo));
        let mut heap = BinaryHeap::with_capacity((us.len() - 1) * (vs.len() - 1));
        for (k, wu) in us.windows(2).enumerate() {
            let &[a, b] = wu else { continue };
            for (l, wv) in vs.windows(2).enumerate() {
                let &[c, d] = wv else { continue };
                let (Some(g0), Some(g1), Some(g2), Some(g3)) = (
                    node(k, l),
                    node(k + 1, l),
                    node(k, l + 1),
                    node(k + 1, l + 1),
                ) else {
                    continue;
                };
                heap.push(self.over_box(
                    fit,
                    cell.spans,
                    (a, b, c, d),
                    [g0, g1, g2, g3],
                    // Need 0: the first boxes give the rank, which is not to depend on the aim.
                    0.0,
                    Tight::Untried,
                    false,
                    budget,
                )?);
            }
        }
        let Some(&first) = heap.peek() else {
            return Err(ApproximateError::Defect {
                why: "a cell has at least one box",
            });
        };
        let Piece {
            upper,
            g,
            bend: (eu, ev),
            ..
        } = first;
        // The lead (module docs): the corners' `|g|` and the bends, within the rank.
        let corner = g.iter().fold(0.0_f64, |m, c| m.max(c.mag()));
        let lead = upper.min(corner + eu + ev);
        Ok(Measured {
            bound: certified(upper),
            rank: upper,
            lead,
            eu,
            ev,
            width,
            past: surely_past(least, within, width),
            // Within the aim already: nothing to finish.
            open: (upper > within || upper.is_nan()).then(|| {
                Box::new(Open {
                    pieces: heap.len(),
                    heap,
                    largest,
                    least,
                })
            }),
        })
    }

    fn tighten(
        &mut self,
        fit: &NurbsSurface<D>,
        cell: Cell,
        measured: &mut Measured,
        within: f64,
        effort: Effort,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), ApproximateError> {
        let Some(open) = measured.open.as_deref_mut() else {
            return Ok(());
        };
        let Open {
            heap,
            pieces,
            largest,
            least,
        } = open;
        // A cell whose lead is within the aim is likely to close: where the deep enclosures
        // are costly, its first boxes, which did not take them, take them before halving.
        let likely = self.source.deep_is_costly() && measured.lead <= within;
        let width = &mut measured.width;
        let mut finished = true;
        while let Some(&top) = heap.peek() {
            let close = (1.0 + CLOSE) * *largest;
            if top.upper <= within || top.upper <= close || *pieces >= MAX_PIECES {
                break;
            }
            if effort == Effort::Decide && surely_past(*least, within, *width) {
                finished = false;
                break;
            }
            stop.check()?;
            let (a, b) = top.u;
            let (c, d) = top.v;
            let [gac, gbc, gad, gbd] = top.g;
            if likely && top.tight == Tight::Untried {
                // A first box of a cell likely to close (module docs): the deep enclosures
                // before it is halved. Not a retry: the same box, its bound met with a
                // tighter enclosure, as a half within reach takes it.
                heap.pop();
                let mut again = self.over_box(
                    fit,
                    cell.spans,
                    (a, b, c, d),
                    top.g,
                    within.max(close),
                    Tight::Untried,
                    true,
                    budget,
                )?;
                again.upper = again.upper.min(top.upper);
                if again.tight == Tight::Untried {
                    again.tight = Tight::Absent;
                }
                heap.push(again);
                continue;
            }
            let by_u = top.eu >= top.ev;
            let split = match (by_u, middle(a, b), middle(c, d)) {
                (true, Some(m), _) | (false, Some(m), None) => Some((true, m)),
                (false, _, Some(m)) | (true, None, Some(m)) => Some((false, m)),
                _ => None,
            };
            let Some((along_u, m)) = split else { break };
            heap.pop();
            let need = within.max(close);
            let (x, y) = if along_u {
                let lo = self.at_point(fit, (m, c), budget)?;
                let hi = self.at_point(fit, (m, d), budget)?;
                let x = self.over_box(
                    fit,
                    cell.spans,
                    (a, m, c, d),
                    [gac, lo, gad, hi],
                    need,
                    top.tight,
                    false,
                    budget,
                )?;
                let y = self.over_box(
                    fit,
                    cell.spans,
                    (m, b, c, d),
                    [lo, gbc, hi, gbd],
                    need,
                    top.tight,
                    false,
                    budget,
                )?;
                *largest = largest.max(lo.mag()).max(hi.mag());
                *least = least.max(lo.lo).max(hi.lo);
                *width = width.max(lo.hi - lo.lo).max(hi.hi - hi.lo);
                (x, y)
            } else {
                let lo = self.at_point(fit, (a, m), budget)?;
                let hi = self.at_point(fit, (b, m), budget)?;
                let x = self.over_box(
                    fit,
                    cell.spans,
                    (a, b, c, m),
                    [gac, gbc, lo, hi],
                    need,
                    top.tight,
                    false,
                    budget,
                )?;
                let y = self.over_box(
                    fit,
                    cell.spans,
                    (a, b, m, d),
                    [lo, hi, gad, gbd],
                    need,
                    top.tight,
                    false,
                    budget,
                )?;
                *largest = largest.max(lo.mag()).max(hi.mag());
                *least = least.max(lo.lo).max(hi.lo);
                *width = width.max(lo.hi - lo.lo).max(hi.hi - hi.lo);
                (x, y)
            };
            for mut child in [x, y] {
                child.upper = child.upper.min(top.upper);
                heap.push(child);
            }
            *pieces += 1;
        }
        measured.bound = certified(heap.peek().map_or(f64::INFINITY, |p| p.upper));
        measured.past = surely_past(*least, within, *width);
        if finished {
            measured.open = None;
        }
        Ok(())
    }
}

/// Whether a cell whose `|g|` is at least `least` at a point is past the aim, and past the
/// rounding of its point enclosures (the widest `width`), whatever its boxes give.
fn surely_past(least: f64, within: f64, width: f64) -> bool {
    least > within && least > FLOOR_UNITS * width
}

fn certified(bound: f64) -> Bound {
    Bound::Certified {
        bound,
        method: Method::Interval,
    }
}

// ---------------------------------------------------------------- sampled

/// The sampled measure over a [`SurfaceFnF64`].
struct Sampled<'a, S>(&'a S);

impl<S: SurfaceFnF64<D>, const D: usize> Measure<D> for Sampled<'_, S> {
    fn domain(&self) -> Extent2d {
        self.0.domain()
    }

    fn joints(&self, _: ParamAxis) -> &[f64] {
        &[]
    }

    fn kinks(&self, _: ParamAxis) -> &[f64] {
        &[]
    }

    fn sample(&self, u: f64, v: f64) -> [f64; D] {
        self.0.eval(u, v)
    }

    fn floor(&self, _: &Extent2d) -> Option<f64> {
        None
    }

    /// The largest `|F - S|` at the cell's grid of samples; the rank the same, split by the
    /// second differences of `F - S` across the middle lines (`|g(a) - 2 g(m) + g(b)| / 2`,
    /// the `h^2 / 8 |g''|` of the certificate at the middle).
    fn cell(
        &mut self,
        fit: &NurbsSurface<D>,
        cell: Cell,
        _within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Measured, ApproximateError> {
        stop.check()?;
        let n = SAMPLE_STEPS;
        budget.charge(((n + 1) * (n + 1)) as u64)?;
        let at = |(lo, hi): (f64, f64), k: usize| {
            if k == n {
                hi
            } else {
                lo + (hi - lo) * (k as f64 / n as f64)
            }
        };
        let mut g = Vec::with_capacity((n + 1) * (n + 1));
        let mut largest = 0.0_f64;
        for k in 0..=n {
            for l in 0..=n {
                let (u, v) = (at(cell.u, k), at(cell.v, l));
                let f = self.0.eval(u, v);
                if !f.iter().all(|x| x.is_finite()) {
                    return Err(ApproximateError::SourceNotFinite { u, v });
                }
                let side = |top: bool| {
                    if top {
                        Approach::Below
                    } else {
                        Approach::Above
                    }
                };
                let s = fit.point([u, v], [side(k == n), side(l == n)])?;
                let mut d = f;
                for (x, y) in d.iter_mut().zip(s) {
                    *x -= y;
                }
                largest = largest.max(d.iter().map(|x| x * x).sum::<f64>().sqrt());
                g.push(d);
            }
        }
        let get = |k: usize, l: usize| g.get(k * (n + 1) + l).copied().unwrap_or([f64::NAN; D]);
        let second = |a: [f64; D], m: [f64; D], b: [f64; D]| {
            let mut s = 0.0;
            for k in 0..D {
                let (Some(a), Some(m), Some(b)) = (a.get(k), m.get(k), b.get(k)) else {
                    continue;
                };
                let x = a - 2.0 * m + b;
                s += x * x;
            }
            0.5 * s.sqrt()
        };
        let h = n / 2;
        let eu = second(get(0, h), get(h, h), get(n, h));
        let ev = second(get(h, 0), get(h, h), get(h, n));
        Ok(Measured {
            bound: Bound::Unproven { sampled: largest },
            rank: largest,
            lead: largest,
            eu,
            ev,
            width: 0.0,
            past: false,
            open: None,
        })
    }
}

// ---------------------------------------------------------------- stated

/// The pin's sampled rule for a source that could be certified, which a caller under
/// [`scx_num::Proofs::Defer`] takes in place of the certificate (research 99 §9.1a option
/// (b), row PF2827): [`approximate`]'s search, each cell measured at the middles of
/// [`STATED_SAMPLES`] by [`STATED_SAMPLES`] equal parts and stating
/// [`STATED_FACTOR`] times the largest distance seen there (the pin's `sampled_offset`,
/// `offset/construction/sheets.rs`, #25785).
struct Stated<'a, S>(&'a S);

/// The samples per direction [`approximate_deferred`] measures on each cell: the middles of
/// this many equal parts, so no sample lies on a cell's sides (the pin's `SAMPLES` of
/// `sampled_patch_bound`).
pub const STATED_SAMPLES: usize = 7;

/// How many times the largest distance seen at a cell's samples the bound
/// [`approximate_deferred`] states: the pin's `SAMPLED_BOUND_FACTOR`, the factor its fast
/// constructions state a sampled error with.
pub const STATED_FACTOR: f64 = 2.0;

impl<S: SurfaceFn<D>, const D: usize> Measure<D> for Stated<'_, S> {
    fn domain(&self) -> Extent2d {
        self.0.domain()
    }

    fn joints(&self, axis: ParamAxis) -> &[f64] {
        self.0.joints(axis)
    }

    fn kinks(&self, axis: ParamAxis) -> &[f64] {
        self.0.kinks(axis)
    }

    fn level_kinks(&self, axis: ParamAxis) -> &[f64] {
        self.0.level_kinks(axis)
    }

    fn seams(&self) -> [bool; 2] {
        self.0.seams()
    }

    fn sample(&self, u: f64, v: f64) -> [f64; D] {
        self.0.eval_f64(u, v)
    }

    fn floor(&self, _: &Extent2d) -> Option<f64> {
        None
    }

    fn splits_each_past(&self) -> bool {
        true
    }

    /// [`STATED_FACTOR`] times the largest `|F - S|` at the cell's middles, the rank and the
    /// lead the same, split by how much the source bends across the cell each way (the second
    /// difference of its points along the first, middle and last lines of samples), as the
    /// pin splits a sampled patch across the direction it bends more in.
    fn cell(
        &mut self,
        fit: &NurbsSurface<D>,
        cell: Cell,
        _within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Measured, ApproximateError> {
        stop.check()?;
        let n = STATED_SAMPLES;
        budget.charge((n * n) as u64)?;
        #[allow(clippy::cast_precision_loss)] // STATED_SAMPLES is small
        let at = |(lo, hi): (f64, f64), k: usize| lo + (hi - lo) * ((k as f64 + 0.5) / n as f64);
        let mut f = Vec::with_capacity(n * n);
        let mut worst = 0.0_f64;
        // The fit's and the source's points at the middles on one grid, each basis once
        // (row PF4513): the pin reads them on the fit's Bezier patch of the cell and on the
        // base's patches (`sampled_patch_bound`); `eval_grid` is `point` bit for bit, and
        // `eval_grid_f64` is `eval_f64` point for point.
        let (us, vs): (Vec<f64>, Vec<f64>) = (0..n).map(|k| (at(cell.u, k), at(cell.v, k))).unzip();
        let mut on_fit = vec![[0.0; D]; n * n];
        fit.eval_grid(&us, &vs, [Approach::Above; 2], &mut on_fit)?;
        let mut source = Vec::with_capacity(n * n);
        self.0.eval_grid_f64(&us, &vs, &mut source);
        for ((&u, row), xs) in us
            .iter()
            .zip(on_fit.chunks_exact(n))
            .zip(source.chunks_exact(n))
        {
            for ((&v, &s), &x) in vs.iter().zip(row).zip(xs) {
                if !x.iter().all(|c| c.is_finite()) {
                    return Err(ApproximateError::SourceNotFinite { u, v });
                }
                let gap = x
                    .iter()
                    .zip(s)
                    .map(|(a, b)| (a - b) * (a - b))
                    .sum::<f64>()
                    .sqrt();
                if !gap.is_finite() {
                    return Err(ApproximateError::SourceNotFinite { u, v });
                }
                worst = worst.max(gap);
                f.push(x);
            }
        }
        let get = |k: usize, l: usize| f.get(k * n + l).copied().unwrap_or([f64::NAN; D]);
        let sag = |a: [f64; D], m: [f64; D], b: [f64; D]| {
            a.iter()
                .zip(m)
                .zip(b)
                .map(|((a, m), b)| {
                    let x = a + b - 2.0 * m;
                    x * x
                })
                .sum::<f64>()
                .sqrt()
        };
        let (h, last) = (n / 2, n - 1);
        let (mut eu, mut ev) = (0.0_f64, 0.0_f64);
        for k in 0..n {
            eu = eu.max(sag(get(0, k), get(h, k), get(last, k)));
            ev = ev.max(sag(get(k, 0), get(k, h), get(k, last)));
        }
        let stated = STATED_FACTOR * worst;
        Ok(Measured {
            bound: Bound::Unproven { sampled: stated },
            rank: stated,
            lead: stated,
            eu,
            ev,
            width: 0.0,
            past: false,
            open: None,
        })
    }
}
