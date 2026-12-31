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
//! tighten, but for the cascade below); a cell bounded by the forms has their rounding share as its width, so
//! [`Ended::Floor`](super::Ended::Floor) reads it. The forms bound from above only: whether a
//! point is surely past the aim, a proof from below, is the first boxes' (their point
//! enclosures), so a net read off its definition is refused as by the interval measure. A piece the source cannot bound has an
//! infinite bound and its spans are halved, as any cell past the aim. There is no branch and
//! bound inside a piece.
//!
//! A cell the forms leave past the aim while their rounding share alone reaches the band the
//! search reads as the rounding (`FLOOR_UNITS` times it past the aim) is left to the interval
//! measure's branch and bound: the forms prove it at no size. A cell the forms prove keeps
//! their bound. This is a proof cascade, per cell (PF2628's dip; [`forms_settle`]).
//!
//! A source whose forms cost less than a box (a path sweep's, row PF8132) says so
//! ([`PieceBound::FORMS_FIRST`]): a search then asks the forms first, and the boxes only for a
//! cell the forms do not settle. The same two proofs, the cheaper one first.
//!
//! A search halves a cell past the aim; a net read from a record is only judged. So where a
//! path sweep's net is read ([`ByPieces::judging`]), every cell the forms leave past the
//! stated bound goes to the interval measure's branch and bound: a net an earlier version
//! proved by the boxes is not read with a larger bound because the forms' is (row PF8132).
//! The same net read turned round (its wall reversed) computes the same forms in another
//! order, a rounding apart, so the bound a forms-first search states has twice its rounding
//! share (a radius: the forms' spread) on top. Without it a cell stated at its forms' very
//! number is past that number by its last bit when read, and the boxes cannot take it back.
//!
//! The forms cost far more than a box (products of degree up to about 34), so a cell the boxes
//! already prove within the aim never builds them (PF2628: SD237's face 15 took 15 to 30
//! thousand forms a round before). A cell's rank depends on the aim through whether its boxes
//! settle it.

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Method;
use scx_num::extent2d::Extent2d;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use scx_nurbs::fit::FLOOR_UNITS;

use super::{ApproximateError, Bound, Cell, Certified, Effort, Measure, Measured, SurfaceFn};

/// A source whose distance from a polynomial piece of the fit has a closed bound
/// ([`ByPieces`]).
pub(crate) trait PieceBound: SurfaceFn<3> {
    /// What bounds one piece, and is quartered.
    type Forms;

    /// Whether a search asks the forms before the first boxes: for a source whose forms cost
    /// less than a box (module docs).
    const FORMS_FIRST: bool = false;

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

/// Whether the forms' proof `p` measures a cell for the search aiming at `within`: it proves
/// the cell within the aim, or its rounding share is short of the band the search reads as
/// the rounding (`FLOOR_UNITS` of it past `within`), so halving can still bring it in. Else the
/// cell is left to the interval measure ([`ByPieces`]'s cascade).
fn forms_settle(p: &PieceProof, within: f64) -> bool {
    p.bound <= within || FLOOR_UNITS * p.rounding <= within
}

/// A cell as the forms' proof `p` measures it, `past` whether a point is surely past the aim.
fn settled(p: &PieceProof, past: bool) -> Measured {
    Measured {
        bound: Bound::Certified {
            bound: p.bound,
            method: Method::Bernstein,
        },
        rank: p.bound,
        lead: p.bound,
        eu: p.bend_u,
        ev: p.bend_v,
        width: p.rounding,
        past,
        open: None,
    }
}

/// The measure over a [`PieceBound`] source (module docs).
pub(crate) struct ByPieces<'a, S> {
    boxes: Certified<'a, S, 3>,
    /// Whether the net is given and none of its cells will be halved (module docs).
    judging: bool,
}

impl<'a, S: PieceBound> ByPieces<'a, S> {
    pub(crate) fn new(source: &'a S) -> Self {
        Self {
            boxes: Certified::new(source),
            judging: false,
        }
    }

    /// The measure of a given net, which no search refines (module docs).
    pub(crate) fn judging(source: &'a S) -> Self {
        Self {
            judging: true,
            ..Self::new(source)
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

    fn level_kinks(&self, axis: ParamAxis) -> &[f64] {
        self.boxes.level_kinks(axis)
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

    /// A cell left to the interval measure ([`Self::cell`]'s cascade) finishes its branch and
    /// bound; a cell the forms bounded has nothing open.
    fn tighten(
        &mut self,
        fit: &NurbsSurface<3>,
        cell: Cell,
        measured: &mut Measured,
        within: f64,
        effort: Effort,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), ApproximateError> {
        self.boxes
            .tighten(fit, cell, measured, within, effort, budget, stop)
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
        if S::FORMS_FIRST && !self.judging {
            let mut closed = self.closed(fit, cell, budget, stop)?;
            // room for another reading of the same net (module docs)
            closed.bound += 2.0 * closed.rounding;
            if forms_settle(&closed, within) {
                return Ok(settled(&closed, false));
            }
            return self.boxes.cell(fit, cell, within, budget, stop);
        }
        let m = self.boxes.cell(fit, cell, within, budget, stop)?;
        if m.open.is_none() {
            return Ok(m);
        }
        let closed = self.closed(fit, cell, budget, stop)?;
        // cascade: a cell the forms leave past the aim while their rounding share alone
        // reaches the band the search reads as the rounding (`FLOOR_UNITS` of it past
        // `within`) is one the forms prove at no size: halving a piece leaves the share where
        // it is (PF2628's dip: a steep continued base whose `G - S` is known to about 1e-11 at
        // coordinates near 1000, which `sqrt(T / x2)` lifts to 2.4e-6 against an aim of
        // 5e-6). Such a cell keeps the interval measure's branch and bound from its first
        // boxes ([`Self::tighten`]), main's route. A cell the forms prove within the aim keeps
        // their bound ([`forms_settle`]). Both routes are complete certified proofs, chosen
        // per cell, and the forms' bound is never asked again with other settings: a proof
        // cascade, as the 12-10 PF2643 ruling (pole_read's pass order), not a retry.
        // Where the net is only judged, no halving brings a cell in: each one past goes there.
        let halvable = !self.judging && forms_settle(&closed, within);
        if !(closed.bound <= within || halvable) {
            return Ok(m);
        }
        // The forms bound from above only. The first boxes' point enclosures still prove
        // a point surely past the aim from below ([`Measured::past`]): a net read off its
        // definition ([`net_bound_by_pieces`](super::net_bound_by_pieces)) is refused by
        // that proof, as by the interval measure.
        Ok(settled(&closed, m.past))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn proof(bound: f64, rounding: f64) -> PieceProof {
        PieceProof {
            bound,
            bend_u: 0.0,
            bend_v: 0.0,
            rounding,
        }
    }

    /// The cascade (PF2628's dip): a cell the forms prove within the aim keeps their bound,
    /// however large their rounding share; one past the aim keeps them while their share is
    /// short of the rounding band, and goes to the interval measure only past it.
    #[test]
    fn the_forms_keep_every_cell_they_prove_and_pass_on_only_their_floor() {
        let within = 5e-6;
        // Proved: kept, with any rounding share up to the bound.
        assert!(forms_settle(&proof(4.9e-6, 0.0), within));
        assert!(forms_settle(&proof(4.9e-6, 4.9e-6), within));
        // Past the aim, its share well under the band: halving can bring it in.
        assert!(forms_settle(&proof(2.8e-3, 1e-12), within));
        assert!(forms_settle(&proof(6e-6, within / FLOOR_UNITS), within));
        // Past the aim at the forms' own floor (the dip's corner cell): interval measure.
        assert!(!forms_settle(&proof(5.3e-6, 2.97e-6), within));
        // A bound that is no number is never taken as proved.
        assert!(!forms_settle(&proof(f64::NAN, 2.97e-6), within));
    }
}
