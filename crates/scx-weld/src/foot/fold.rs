// Written for solidcorex. Apache-2.0.
//! Whether a bead's toes go on along the joint with its stations (row PF1580), decided up
//! front from the geometry and enclosed, not read off the built body.
//!
//! Each station's plane is square to the joint at its point `R(t)`, and a toe `P(t)` lies
//! in it: `(P − R) · R′ = 0`. Its derivative gives `P′ · R′ = |R′|² − (P − R) · R″`, and the
//! same holds for every point of a section that moves with the stations, linear in the
//! point. So the section's points all move forward with the stations exactly where `|R′|²
//! − (Q − R) · R″` is above 0 at its corners, the root (where it is `|R′|²`) and both toes,
//! and, for an arc, at the arc's points, which lie within `|sagitta|` of the chord: within
//! `|sagitta| |R″|` of the chord's value. Where a toe's value is below 0 the toe runs back
//! against the stations: the crown through the toes folds over itself and crosses the
//! stations' planes behind it, and its side faces' trims cross (a leg past the joint's
//! radius of curvature towards that toe; leg 22 along the branch of a tee of tubes 20 on
//! 40, where the joint's radius is 17.3 at its saddles). The pin builds no body there
//! either: its feet's proof is not certified (`NotCertified`) at such legs.
//!
//! The test is first read with the leg alone: `|Q − R|` is at most the larger leg plus the
//! sagitta's size, so `reach |R″| < |R′|²` over a piece of the joint, enclosed through the
//! curve's derivatives, clears it with no toe solved. Pieces it does not clear are cut into
//! the parts both sides' feet are proved over ([`Joint::side_pieces`],
//! [`Joint::prove_part`]), each part's leader and feet enclosed as models in its parameter
//! ([`bound::foot_over`]), and each toe's value enclosed: above 0 clears the part, below 0
//! over the whole part proves the fold, and anything else halves the part at new toes,
//! [`bound::BOUND_HALVINGS`] times at most. A part still open then (one holding the
//! parameter where a toe turns back) leaves the bead not certified only once every other
//! part is read: a part proved to run back anywhere refuses it as folding.

use scx_brep::op::Cx;
use scx_num::budget::Budget;
use scx_num::interval::Ivl;
use scx_num::units::Length;

use super::Joint;
use super::bound::{self, Part, series};
use super::proof::{LegLaw, PROOF_HALVINGS};
use crate::error::{BeadError, BeadRefusal, BeadUnsupported};

/// What one part's enclosure decides.
enum Advance {
    /// Every point of the section moves forward with the stations over the part.
    Clear,
    /// Side `i`'s toe runs back against the stations over the whole part.
    Back(usize),
    /// Neither is enclosed.
    Open,
}

impl Joint<'_> {
    /// Refuses a bead whose section does not move forward with its stations over every span
    /// of `within` at the whole legs and the sagitta `sagitta` (the module's test):
    /// [`BeadRefusal::ToeFolds`] where a toe is proved to run back, [`BeadUnsupported::NotCertified`]
    /// where neither is decided after the halvings, and the feet's proof's own refusal where
    /// a side's feet are not proved over a span.
    ///
    /// # Errors
    ///
    /// Those refusals, budget and stop.
    pub(super) fn toes_go_on(
        &self,
        sagitta: f64,
        within: &[[f64; 2]],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        let legs = self.legs();
        let size = sagitta.abs();
        let reach = legs[0].max(legs[1]) + size;
        for &[a, b] in within {
            let open: Vec<[f64; 2]> = self
                .segment_breaks(a, b)
                .windows(2)
                .filter_map(|w| match *w {
                    [x, y] if !self.near_enough(x, y, reach) => Some([x, y]),
                    _ => None,
                })
                .collect();
            for &[x, y] in &open {
                // perf: each piece the leg alone does not clear solves both sides' toes at
                // its proof stations again, as the sagitta's bound does over the same span
                // (not shared): the tee's crown search, sagitta 5 on legs 4, costs 1.11x
                // main (21.96 to 24.47 G); PF1580
                cx.stop.check()?;
                self.go_on_over(legs, size, [x, y], budget, cx)?;
            }
        }
        Ok(())
    }

    /// Every point within `reach` of the joint in a station's plane moves forward with the
    /// stations over `[a, b]`: `reach |R″| < |R′|²` enclosed over it.
    fn near_enough(&self, a: f64, b: f64, reach: f64) -> bool {
        if a >= b {
            return true;
        }
        let jet = self.curve.enclose_derivs_over::<2>(Ivl::new(a, b));
        let [e1, e2] = jet.d;
        let speed = e1.dot(e1);
        let turn = e2.dot(e2).sqrt() * Ivl::from(reach);
        speed.lo > 0.0 && turn.hi < speed.lo
    }

    /// The module's enclosed test over the piece `span`, at the legs `legs` and a sagitta of
    /// size `size`.
    fn go_on_over(
        &self,
        legs: [f64; 2],
        size: f64,
        span: [f64; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        let law = LegLaw::whole(legs);
        let [a, b] = span;
        let not_certified = |this: &Self, parts: usize, budget: &mut Budget| {
            // the feet's own refusal first, as the sagitta's bound names it
            this.prove_law(law, a, b, budget, cx)?;
            Err(BeadError::Unsupported(BeadUnsupported::NotCertified {
                halvings: bound::BOUND_HALVINGS,
                stations: parts,
            }))
        };
        // both sides on one partition, their parameters matched
        let Some(paired) = self.paired_pieces(law, a, b, budget, cx)? else {
            return not_certified(self, 0, budget);
        };
        let mut work: Vec<(_, usize, usize)> =
            paired.into_iter().map(|ends| (ends, 0, 0)).collect();
        let mut parts = work.len();
        // a part left open after its halvings: the bead is not certified unless another part
        // proves a toe runs back, so the rest are still read
        let mut open = false;
        // (ends, halvings for the feet's proof, halvings for the test)
        while let Some((ends, proving, deciding)) = work.pop() {
            cx.stop.check()?;
            budget.charge(1)?;
            let [start, end] = &ends;
            let (Some(from), Some(to)) = (start.first(), end.first()) else {
                return not_certified(self, parts, budget);
            };
            let (lo, hi) = (from.t.min(to.t), from.t.max(to.t));
            if self.near_enough(lo, hi, legs[0].max(legs[1]) + size) {
                continue;
            }
            let (proving, deciding) = match self.prove_part(&ends, legs) {
                None if proving >= PROOF_HALVINGS => {
                    open = true;
                    continue;
                }
                None => (proving + 1, deciding),
                Some(part) => match self.part_advance(&part, size) {
                    Advance::Clear => continue,
                    Advance::Back(i) => {
                        let (Some(sup), Some(toe)) = (self.supports.get(i), start.get(i)) else {
                            return not_certified(self, parts, budget);
                        };
                        return Err(BeadError::Refused(BeadRefusal::ToeFolds {
                            face: sup.face,
                            leg: Length::from_mm(sup.leg),
                            at: toe.foot,
                        }));
                    }
                    Advance::Open if deciding >= bound::BOUND_HALVINGS => {
                        open = true;
                        continue;
                    }
                    Advance::Open => (proving, deciding + 1),
                },
            };
            let Some(mid) = self.middle_toes(&ends, legs, budget, cx)? else {
                open = true;
                continue;
            };
            let [from, to] = ends;
            parts += 1;
            work.push(([mid, to], proving, deciding));
            work.push(([from, mid], proving, deciding));
        }
        if open {
            return not_certified(self, parts, budget);
        }
        Ok(())
    }

    /// The module's test enclosed over `part`, a sagitta of size `size`: the leader, its
    /// derivative and its second derivative as models of degree 2 in the part's `τ` (by
    /// their jets at the part's middle and the next derivative over its inside, as
    /// [`Joint::part_bound`] reads them), each foot polished from its piece's path
    /// ([`bound::foot_over`]).
    fn part_advance(&self, part: &Part, size: f64) -> Advance {
        let (from, to) = part.span();
        let tm = 0.5 * (from + to);
        let h = Ivl::from(0.5 * (to - from));
        let at = self.curve.enclose_derivs_over::<3>(Ivl::from(tm));
        let over = self
            .curve
            .enclose_derivs_over::<4>(Ivl::new(from.next_up(), to.next_down()));
        let ([e1, e2, e3], [_, e2o, e3o, e4o]) = (at.d, over.d);
        let half = Ivl::from(0.5) * h * h;
        let root = series([at.point.to_vec(), e1 * h, e2o * half]);
        let tangent = series([e1, e2 * h, e3o * half]);
        let second = series([e2, e3 * h, e4o * half]);
        let speed = tangent.dot(tangent);
        // an arc's points lie within `size` of the chord
        let off = second.dot(second).range().sqrt() * Ivl::from(size);
        let mut clear = true;
        for (i, (sup, path)) in self.supports.iter().zip(&part.paths).enumerate() {
            let Some((foot, _)) = bound::foot_over(sup, path, h, root, tangent) else {
                return Advance::Open;
            };
            let toe = (speed - (foot - root).dot(second)).range();
            if !(toe.lo.is_finite() && toe.hi.is_finite()) {
                return Advance::Open;
            }
            if toe.hi < 0.0 {
                return Advance::Back(i);
            }
            clear &= toe.lo - off.hi > 0.0;
        }
        if clear && off.hi.is_finite() {
            Advance::Clear
        } else {
            Advance::Open
        }
    }
}
