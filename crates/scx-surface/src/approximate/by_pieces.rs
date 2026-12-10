// Written for solidcorex. Apache-2.0.
//! [`ByPieces`]: the measure of [`approximate`](super::approximate)'s search for a source whose
//! distance from a polynomial piece of the fit has a closed bound ([`PieceBound`]): an offset
//! of a net bounds it by the pin's error forms (`offset/construction/sheets.rs`, `ErrorForms`;
//! 88 "offset-errorform-1 slice 1: design", PF2628). One driver: the search, its knots and its
//! stopping rules are the module's; only the bound of a cell differs.
//!
//! Each cell first takes the interval measure's first boxes ([`Certified`]'s `cell`: its
//! point enclosures, its rank, lead and bends). The boxes settle only a cell they prove within
//! the aim; that is the cell's measure, as the interval measure's. Every other cell is measured
//! by the forms: it is cut at the source's breaks (as the boxes cut it), and each piece is
//! bounded by the source ([`PieceBound::forms`]) and by its four quarters, keeping the smaller
//! (the pin's `patch_proof`). The largest piece's bound is the cell's bound, rank and lead, and
//! the pieces' bends steer the knots. Which measure a cell takes is decided from its first
//! boxes before the forms are built, never after one fails. The bound is final (nothing to
//! tighten); a cell bounded by the forms has their rounding share as its width, so
//! [`Ended::Floor`](super::Ended::Floor) reads it. The forms bound from above only: whether a
//! point is surely past the aim, a proof from below, is the first boxes' (their point
//! enclosures), so a net read off its definition is refused as by the interval measure. A piece the source cannot bound has an
//! infinite bound and its spans are halved, as any cell past the aim. There is no branch and
//! bound inside a piece.
//!
//! The forms cost far more than a box (products of degree up to about 34), so a cell the boxes
//! already prove within the aim never builds them (PF2628: SD237's face 15 took 15 to 30
//! thousand forms a round before). A cell's rank depends on the aim through whether its boxes
//! settle it.

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Method;
use scx_num::extent2d::Extent2d;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::{ApproximateError, Bound, Cell, Certified, Measure, Measured, SurfaceFn};

/// A source whose distance from a polynomial piece of the fit has a closed bound
/// ([`ByPieces`]).
pub(crate) trait PieceBound: SurfaceFn<3> {
    /// What bounds one piece, and is quartered.
    type Forms;

    /// The closed bound's forms of `|F(u, v) - S(u, v)|` over `uv`, a box inside one span of
    /// `fit` each way and between two neighbouring breaks of the source
    /// ([`SurfaceFn::breaks`]): `S` there is one polynomial piece and so is the source's own
    /// definition's input.
    ///
    /// # Errors
    ///
    /// The fit's or the source's piece could not be read.
    fn forms(&self, fit: &NurbsSurface<3>, uv: Extent2d) -> Result<Self::Forms, ApproximateError>;

    /// The bound the forms prove over their box: infinite where it cannot be proved there.
    fn proof(&self, forms: &Self::Forms) -> PieceProof;

    /// The forms of the box's quarters, the `(u, v)` halves `(low, low)`, `(low, high)`,
    /// `(high, low)` and `(high, high)`.
    fn quarters(&self, forms: &Self::Forms) -> [Self::Forms; 4];
}

/// What [`PieceBound::proof`] proves of one box.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct PieceProof {
    /// The bound: certified, every rounding included.
    pub(crate) bound: f64,
    /// How the error bends along `u` over the box: what a knot at its middle `u` would take
    /// off, to first order (the interval measure's `hu^2 / 8 sup |g_uu|`). It steers the
    /// knots only.
    pub(crate) bend_u: f64,
    /// The same along `v`.
    pub(crate) bend_v: f64,
    /// The share of `bound` that is rounding: how much it would be less with every computed
    /// number exact.
    pub(crate) rounding: f64,
}

/// The measure over a [`PieceBound`] source (module docs).
pub(crate) struct ByPieces<'a, S> {
    boxes: Certified<'a, S, 3>,
}

impl<'a, S: PieceBound> ByPieces<'a, S> {
    pub(crate) fn new(source: &'a S) -> Self {
        Self {
            boxes: Certified::new(source),
        }
    }

    /// The largest bound of the cell's pieces (module docs), with the largest rounding share.
    #[allow(clippy::too_many_lines)]
    fn closed(
        &self,
        fit: &NurbsSurface<3>,
        cell: Cell,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<PieceProof, ApproximateError> {
        let [cu, cv] = &self.boxes.cuts;
        let inner = |(lo, hi): (f64, f64), cuts: &[f64]| {
            let mut t = vec![lo];
            t.extend(cuts.iter().copied().filter(|&c| lo < c && c < hi));
            t.push(hi);
            t
        };
        let (us, vs) = (inner(cell.u, cu), inner(cell.v, cv));
        let source = self.boxes.source;
        let mut out = PieceProof {
            bound: 0.0,
            bend_u: 0.0,
            bend_v: 0.0,
            rounding: 0.0,
        };
        // NaN is kept: no acceptance passes it.
        let worse = |a: f64, b: f64| {
            if b.partial_cmp(&a).is_none_or(core::cmp::Ordering::is_gt) {
                b
            } else {
                a
            }
        };
        for wu in us.windows(2) {
            let &[a, b] = wu else { continue };
            for wv in vs.windows(2) {
                let &[c, d] = wv else { continue };
                stop.check()?;
                budget.charge(1)?;
                let uv = Extent2d::from_bounds(a, c, b, d).ok_or(ApproximateError::Defect {
                    why: "the breaks of the search increase strictly",
                })?;
                let forms = source.forms(fit, uv)?;
                let mut p = source.proof(&forms);
                // The quarters' bound and rounding; the bends stay the piece's.
                let (qb, qr) = source
                    .quarters(&forms)
                    .iter()
                    .map(|q| source.proof(q))
                    .fold((0.0, 0.0), |(b, r): (f64, f64), q| {
                        (worse(b, q.bound), r.max(q.rounding))
                    });
                if qb < p.bound || p.bound.is_nan() {
                    p.bound = qb;
                    p.rounding = qr;
                }
                out.bound = worse(out.bound, p.bound);
                out.bend_u = worse(out.bend_u, p.bend_u);
                out.bend_v = worse(out.bend_v, p.bend_v);
                out.rounding = out.rounding.max(p.rounding);
            }
        }
        Ok(out)
    }
}

impl<S: PieceBound> Measure<3> for ByPieces<'_, S> {
    fn domain(&self) -> Extent2d {
        self.boxes.domain()
    }

    fn joints(&self, axis: ParamAxis) -> &[f64] {
        self.boxes.joints(axis)
    }

    fn kinks(&self, axis: ParamAxis) -> &[f64] {
        self.boxes.kinks(axis)
    }

    fn seams(&self) -> [bool; 2] {
        self.boxes.seams()
    }

    fn refitted(&mut self) {
        self.boxes.refitted();
    }

    fn next_column(&mut self) {
        self.boxes.next_column();
    }

    fn cell_done(&mut self) {
        self.boxes.cell_done();
    }

    fn sample(&self, u: f64, v: f64) -> [f64; 3] {
        self.boxes.sample(u, v)
    }

    fn floor(&self, domain: &Extent2d) -> Option<f64> {
        self.boxes.floor(domain)
    }

    /// The first boxes, and the forms where they leave the cell open (module docs).
    fn cell(
        &mut self,
        fit: &NurbsSurface<3>,
        cell: Cell,
        within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Measured, ApproximateError> {
        let m = self.boxes.cell(fit, cell, within, budget, stop)?;
        if m.open.is_none() {
            return Ok(m);
        }
        let closed = self.closed(fit, cell, budget, stop)?;
        Ok(Measured {
            bound: Bound::Certified {
                bound: closed.bound,
                method: Method::Bernstein,
            },
            rank: closed.bound,
            lead: closed.bound,
            eu: closed.bend_u,
            ev: closed.bend_v,
            width: closed.rounding,
            // The forms bound from above only. The first boxes' point enclosures still prove
            // a point surely past the aim from below ([`Measured::past`]): a net read off its
            // definition ([`net_bound_by_pieces`](super::net_bound_by_pieces)) is refused by
            // that proof, as by the interval measure.
            past: m.past,
            open: None,
        })
    }
}
