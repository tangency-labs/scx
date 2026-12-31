// Written for solidcorex. Apache-2.0.
//! [`merge`]: the cellular merge of any number of operands, and the selections over it
//! (BO12, 75 §7; 04 row 16).
//!
//! - **Cells.** The operands' boundaries cut space into cells; each is labelled by the
//!   operands it lies in, a [`Membership`] (bit `i` operand `i`). A selection says which
//!   cells are solid in its result ([`Rule`]) and keeps the faces between them that its
//!   [`Faces`](crate::Faces) asks for.
//! - **The fold.** The merge is built a tool at a time: the merge of the operands before
//!   `k` is a body of walls (every cell in an operand its own region, the faces between
//!   them two-sided), each region labelled with its cell, and stages 1 to 6 against
//!   operand `k` cut each of its cells in two, the part in `k` and the part out. A piece of
//!   the walls body lies between the cells of its two regions, operand `k` added on both
//!   sides (inside `k`), neither (outside) or the side `k`'s material faces (on a face of
//!   `k`); a piece of `k` lies in one region of the walls body, `k` added on its material
//!   side ([`Labels`]). The last tool's stages are kept unbuilt: each selection builds its
//!   result from them, and the merge's work is spent once.
//! - **Geometry alone.** A cell's membership is a property of its points (the operands
//!   whose material holds them), and each step labels a piece by where it lies, never by
//!   the order the operands came in; the radial order about an edge is the cyclic order of
//!   its fins' angles ([`pinch`](crate::pinch)), the same whichever fin it starts from. So
//!   the cells, their memberships and the order of faces about each edge are the same for
//!   any order of the operands, up to the ids the fold gives them.
//! - **Lineage.** Each step's changes are composed with the fold's so far
//!   ([`Changes::then`]): a selection's changes are against operand 0, operand `k`'s
//!   entities named as operand `k`.

use std::borrow::Cow;
use std::collections::BTreeMap;

use scx_brep::op::{Cx, Done, MergeFaces, Outcome, Report};
use scx_brep::{Brep, Changes, CrossProof, Draft, Operand, RegionId};

use crate::boolean::{Meet, NoItems, meet_sampling, same_document};
use crate::build::{Built, build};
use crate::cells::{Faces, Labels, Membership, Rule};
use crate::contact::{Sampling, note_taken};
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal};
use crate::geom::Operands;
use crate::given::Incidences;
use crate::wires::Wires;

/// A body the merge holds: an operand, or one it made.
#[derive(Debug)]
enum Held<'a> {
    Operand(&'a Brep),
    Made(Brep),
}

impl Held<'_> {
    const fn get(&self) -> &Brep {
        match self {
            Held::Operand(b) => b,
            Held::Made(b) => b,
        }
    }
}

/// The cellular merge of a list of operands: their cells, ready for any number of
/// selections ([`select`](Self::select)), each of which builds its result from the merge's
/// stages without redoing them.
#[derive(Debug)]
pub struct Merged<'a> {
    /// Stages 1 to 6 of the fold's body against the last operand.
    meet: Meet,
    fold: Fold<'a>,
    /// The operands' wires and lone vertices, taken out for the stages and written back by
    /// each selection (PT60).
    wires: Option<Box<Wires>>,
}

/// What the merge holds beside its last stages.
#[derive(Debug)]
struct Fold<'a> {
    /// The operands as the caller gave them, for what the result alone has (row PF8581).
    operands: Vec<&'a Brep>,
    /// The walls body of the operands before the last (operand 0 itself for two).
    left: Held<'a>,
    /// The last operand (an empty body for one operand).
    tool: Held<'a>,
    /// The cell each of `left`'s regions is: `None` where `left` is operand 0.
    cells: Option<BTreeMap<RegionId, Membership>>,
    /// The last operand's cell alone.
    bit: Membership,
    /// The fold's changes so far, against operand 0: `None` where `left` is operand 0.
    changes: Option<Changes>,
    /// What drawing in operand 0's records changed ([`crate::clearance`]), where `left` is
    /// operand 0 so drawn in.
    first: Option<Changes>,
    /// Whether the last stages' operands were drawn in: such a one's own pairs are asked again.
    drawn: [bool; 2],
    /// The last operand's number.
    last: Operand,
    /// How many operands.
    count: usize,
    /// The work the merge spent.
    work: u64,
    /// The selection's solid cells the last stages were asked with ([`merge_for`]).
    asked: Option<crate::mouth::Pinch>,
    /// The marks of stage 2's sampled decisions in the steps before the last (row PF3627),
    /// recorded on each selection with the last step's.
    sampled: Vec<crate::contact::Taken>,
}

/// The cells of a merge as a body: every cell in an operand a region of its own, the faces
/// between cells kept (walls between two solid cells), with each region's cell.
#[derive(Debug)]
pub struct Cells {
    /// The body, its changes against operand 0, and the merge's work and its own.
    pub done: Done<NoItems>,
    /// The cell each region of the body is; the outside is in none.
    pub regions: BTreeMap<RegionId, Membership>,
}

impl Outcome for Cells {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn warnings(&self) -> Cow<'_, [scx_brep::op::Warning]> {
        Cow::Borrowed(&self.done.report.warnings)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// A cell is solid in the walls body when it lies in some operand.
fn in_some(m: Membership) -> bool {
    m != Membership::NONE
}

/// The walls body's selection: every cell in an operand solid, every face between two
/// cells kept.
const WALLS: Rule<'static> = Rule {
    solid: &in_some,
    faces: Faces::Walls,
};

fn number(i: usize) -> Operand {
    Operand::from_raw(u32::try_from(i).unwrap_or(u32::MAX))
}

/// The cellular merge of `operands` (BO12, 75 §7): stages 1 to 6 over all of them, the
/// cells they cut space into labelled by the operands each lies in (bit `i` of its
/// [`Membership`] for `operands[i]`). Nothing is built until a selection asks
/// ([`Merged::select`], [`Merged::cells`]); [`combine`](crate::combine) is the selection
/// over two.
///
/// Each cell's membership, and the order of faces about each shared edge, is fixed by the
/// geometry alone: merging the operands in another order gives the same cells, labelled
/// the same once the bits are renumbered (module docs).
///
/// All operands are finished bodies of `cx.doc`. The merge's work is charged to `cx`'s
/// budget, and again to each selection's (a selection's report counts the merge's work and
/// its own).
///
/// # Errors
///
/// - [`BooleanRefusal::NoOperands`] for an empty list, and
///   [`BooleanRefusal::TooManyOperands`] for more than 64.
/// - [`BooleanRefusal::OtherDocument`] for an operand finished under another resolution.
/// - Otherwise as [`boolean`](crate::boolean), for the operands taken in turn: an error
///   while operand `k` is merged names operand `k` for its entities, and operand 0 for
///   the merge of the operands before it (operand 0 itself when `k` is 1).
pub fn merge<'a>(operands: &[&'a Brep], cx: &mut Cx<'_>) -> Result<Merged<'a>, BooleanError> {
    merge_for(operands, None, &Incidences::NONE, cx)
}

/// [`merge`], its last stages asked with the solid cells of the one selection to follow
/// (`pinch`) and with `facts` stated, where the merge is of two operands: stage 4 then opens a wall that selection
/// pinches at a tangent contact ([`crate::mouth`], PF2786) without the stages run twice.
///
/// # Errors
///
/// As [`merge`].
pub(crate) fn merge_for<'a>(
    operands: &[&'a Brep],
    pinch: Option<crate::mouth::Pinch>,
    facts: &Incidences,
    cx: &mut Cx<'_>,
) -> Result<Merged<'a>, BooleanError> {
    cx.own_budget(|budget, cx| merge_on(operands, pinch, facts, budget, cx))
}

fn merge_on<'a>(
    operands: &[&'a Brep],
    pinch: Option<crate::mouth::Pinch>,
    facts: &Incidences,
    budget: &mut scx_num::budget::Budget,
    cx: &mut Cx<'_>,
) -> Result<Merged<'a>, BooleanError> {
    let count = operands.len();
    if operands.is_empty() {
        return Err(BooleanError::Refused(BooleanRefusal::NoOperands));
    }
    let bit = Membership::of(count.max(2) - 1).ok_or(BooleanError::Refused(
        BooleanRefusal::TooManyOperands { count },
    ))?;
    for (i, body) in operands.iter().enumerate() {
        same_document(body, number(i), cx)?;
    }
    let doc = *cx.doc;
    let wires = Wires::of(operands, doc)?.map(Box::new);
    let used: Vec<&Brep> = wires
        .as_ref()
        .map_or_else(|| operands.to_vec(), |w| w.stripped().collect());
    // A stripped operand is a copy the merge holds, not the operand the caller lent.
    let held = |i: usize| -> Result<Held<'a>, BooleanError> {
        match (&wires, operands.get(i), used.get(i)) {
            (None, Some(&b), _) => Ok(Held::Operand(b)),
            (_, _, Some(&b)) => Ok(Held::Made(b.clone())),
            _ => Err(build_defect()),
        }
    };
    let (middle, tool) = if let Some((_, middle)) = used.get(1..).and_then(<[_]>::split_last) {
        (middle, held(count - 1)?)
    } else {
        let (empty, _) = Draft::new()
            .finish(&doc)
            .map_err(|_| BooleanError::Defect(BooleanDefect::Build))?;
        (used.get(1..).unwrap_or_default(), Held::Made(empty))
    };
    let mut left = held(0)?;
    let mut cells: Option<BTreeMap<RegionId, Membership>> = None;
    let mut sampled = Vec::new();
    let mut fold: Option<Changes> = None;
    let mut first: Option<Changes> = None;
    for (i, &b) in middle.iter().enumerate() {
        let k = number(i + 1);
        let ops = Operands { a: left.get(), b };
        let drawn = crate::clearance::drawn_in(ops, doc, cx.promotes(), budget, cx.stop)?;
        if let Some((body, changes)) = drawn.a {
            fold = Some(match fold {
                Some(f) => f.then(changes, &body, |o| o),
                None => changes,
            });
            left = Held::Made(body);
        }
        let b = drawn.b.as_ref().map_or(b, |(b, _)| b);
        let ops = Operands { a: left.get(), b };
        let labels = Labels {
            cells: cells.as_ref(),
            tool: Membership::of(i + 1).ok_or_else(build_defect)?,
        };
        let at = |e: BooleanError| e.at_step(k);
        let mut sampling = Sampling::new(cx.settings.proofs).promoting(cx.promotes());
        let (met, _) = meet_sampling(
            ops,
            &Incidences::NONE,
            None,
            doc,
            cx.settings.proofs,
            &mut sampling,
            budget,
            cx.stop,
        )
        .map_err(|e| {
            let e = sampling.refused(cx, at(e));
            note_taken(cx, &sampled, e)
        })?;
        sampled.extend(met.sampled.iter().cloned());
        let Built {
            body,
            changes,
            cells: made,
            ..
        } = build(
            ops,
            met.imprinted,
            &met.ff,
            &met.classes,
            &WALLS,
            labels,
            true,
            MergeFaces::KeepOperandEdges,
            cx.promotes(),
            doc,
            budget,
            cx.stop,
            cx.trace,
        )
        .map_err(|e| note_taken(cx, &sampled, at(e)))?;
        fold = Some(compose(fold, changes, &body, k));
        cells = Some(made.ok_or_else(build_defect)?);
        left = Held::Made(body);
    }
    let last = number(count.max(2) - 1);
    let mut tool = tool;
    let ops = Operands {
        a: left.get(),
        b: tool.get(),
    };
    let made = crate::clearance::drawn_in(ops, doc, cx.promotes(), budget, cx.stop)?;
    let drawn = [made.a.is_some(), made.b.is_some()];
    if let Some((body, changes)) = made.a {
        match fold.take() {
            Some(f) => fold = Some(f.then(changes, &body, |o| o)),
            None => first = Some(changes),
        }
        left = Held::Made(body);
    }
    if let Some((body, _)) = made.b {
        tool = Held::Made(body);
    }
    let ops = Operands {
        a: left.get(),
        b: tool.get(),
    };
    // stated of two operands as they are, and of no fold's
    let none = Incidences::NONE;
    let facts = if count == 2 { facts } else { &none };
    let asked = pinch.filter(|_| cells.is_none());
    let mut sampling = Sampling::new(cx.settings.proofs).promoting(cx.promotes());
    let (met, _) = meet_sampling(
        ops,
        facts,
        asked,
        doc,
        cx.settings.proofs,
        &mut sampling,
        budget,
        cx.stop,
    )
    .map_err(|e| {
        let e = if count > 2 { e.at_step(last) } else { e };
        let e = sampling.refused(cx, e);
        note_taken(cx, &sampled, e)
    })?;
    Ok(Merged {
        wires,
        meet: met,
        fold: Fold {
            operands: operands.to_vec(),
            left,
            tool,
            cells,
            bit,
            changes: fold,
            first,
            drawn,
            last,
            count,
            work: budget.used(),
            asked,
            sampled,
        },
    })
}

const fn build_defect() -> BooleanError {
    BooleanError::Defect(BooleanDefect::Build)
}

/// The fold's changes so far, then a step's, its tool operand `k`.
fn compose(fold: Option<Changes>, step: Changes, body: &Brep, k: Operand) -> Changes {
    let renumber = |o: Operand| if o.raw() == 1 { k } else { o };
    match fold {
        Some(fold) => fold.then(step, body, renumber),
        // The first step's tool is operand 1 already.
        None => step,
    }
}

impl Merged<'_> {
    /// How many operands were merged.
    #[must_use]
    pub const fn operands(&self) -> usize {
        self.fold.count
    }

    /// The work the merge spent (charged again to each selection).
    #[must_use]
    pub const fn work(&self) -> u64 {
        self.fold.work
    }

    /// The selection `rule` over the merge's cells, built in operand 0's edit: the cells
    /// `rule` makes solid, bounded by the faces between solid and void cells, and the
    /// faces its [`Faces`](crate::Faces) keep beyond them, as [`combine`](crate::combine)
    /// builds for two operands. Its changes are against operand 0, operand `k`'s entities
    /// named as operand `k`; its report's work is the merge's and the selection's.
    ///
    /// # Errors
    ///
    /// [`BooleanError::Exhausted`] when `cx`'s budget, charged the merge's work first, runs
    /// out; otherwise as [`boolean`](crate::boolean)'s stage 6.
    pub fn select(&self, rule: &Rule<'_>, cx: &mut Cx<'_>) -> Result<Done<NoItems>, BooleanError> {
        self.select_with(rule, MergeFaces::KeepOperandEdges, cx)
    }

    /// [`select`](Self::select), merging faces across an operand's own edges as `across`
    /// says ([`boolean_with`](crate::boolean_with)).
    ///
    /// # Errors
    ///
    /// As [`select`](Self::select).
    pub fn select_with(
        &self,
        rule: &Rule<'_>,
        across: MergeFaces,
        cx: &mut Cx<'_>,
    ) -> Result<Done<NoItems>, BooleanError> {
        let (done, _, _) = self
            .fold
            .built(self.meet.clone(), rule, false, None, across, cx)?;
        self.with_wires(rule, done, cx)
    }

    /// [`select_with`](Self::select_with) taking the merge, so its stages are not copied.
    pub(crate) fn into_select(
        self,
        rule: &Rule<'_>,
        across: MergeFaces,
        cx: &mut Cx<'_>,
    ) -> Result<Done<NoItems>, BooleanError> {
        let (done, _, _) = self.fold.built(self.meet, rule, false, None, across, cx)?;
        match self.wires {
            Some(w) => w.apply(rule, done, cx),
            None => Ok(done),
        }
    }

    /// [`into_select`](Self::into_select) with the result's crossing proof (research 101):
    /// for two operands, the face pairs stage 4 and the operands answered, proved on the body
    /// as built before any wire is written back (so a face a wire touches loses it); for more,
    /// an empty proof.
    ///
    /// `inherit` says which operands' own pairs hold ([`crate::proof::proved`]).
    pub(crate) fn into_select_proved(
        self,
        rule: &Rule<'_>,
        across: MergeFaces,
        inherit: [bool; 2],
        cx: &mut Cx<'_>,
    ) -> Result<(Done<NoItems>, CrossProof), BooleanError> {
        let (done, _, proof) =
            self.fold
                .built(self.meet, rule, false, Some(inherit), across, cx)?;
        let proof = proof.unwrap_or_else(|| CrossProof::new(&done.body, []));
        let done = match self.wires {
            Some(w) => w.apply(rule, done, cx)?,
            None => done,
        };
        Ok((done, proof))
    }

    /// `done` with the operands' wires the selection `rule` keeps written into it.
    fn with_wires(
        &self,
        rule: &Rule<'_>,
        done: Done<NoItems>,
        cx: &mut Cx<'_>,
    ) -> Result<Done<NoItems>, BooleanError> {
        match &self.wires {
            Some(w) => w.apply(rule, done, cx),
            None => Ok(done),
        }
    }

    /// The merge's cells as a body ([`Cells`]): every cell in an operand its own region,
    /// labelled with its membership.
    ///
    /// # Errors
    ///
    /// As [`select`](Self::select).
    pub fn cells(&self, cx: &mut Cx<'_>) -> Result<Cells, BooleanError> {
        let (done, regions, _) = self.fold.built(
            self.meet.clone(),
            &WALLS,
            true,
            None,
            MergeFaces::KeepOperandEdges,
            cx,
        )?;
        let done = self.with_wires(&WALLS, done, cx)?;
        Ok(Cells {
            done,
            regions: regions.ok_or_else(build_defect)?,
        })
    }
}

/// A selection built, with the result's cells and its crossing proof where they were asked
/// for.
type Selected = (
    Done<NoItems>,
    Option<BTreeMap<RegionId, Membership>>,
    Option<CrossProof>,
);

impl Fold<'_> {
    /// The selection `rule` built from `meet`, with the result's cells where `cells`, and
    /// its crossing proof where `prove` names which operands' own pairs hold and the fold is
    /// of two operands.
    fn built(
        &self,
        meet: Meet,
        rule: &Rule<'_>,
        cells: bool,
        prove: Option<[bool; 2]>,
        across: MergeFaces,
        cx: &mut Cx<'_>,
    ) -> Result<Selected, BooleanError> {
        // stage 2's decisions, noted at body level where the selection refuses (row PF3627)
        let taken: Vec<_> = self.sampled.iter().chain(&meet.sampled).cloned().collect();
        let (mut done, regions, proof) = cx
            .own_budget(|budget, cx| self.selected(meet, rule, cells, prove, across, budget, cx))
            .map_err(|e| note_taken(cx, &taken, e))?;
        // The cells keep every wall between them, so nothing there is read as a touch.
        if !cells {
            done = done.say_pinched(&self.operands);
        }
        Ok((done, regions, proof))
    }

    /// [`Fold::built`] before a refusal's notes.
    fn selected(
        &self,
        meet: Meet,
        rule: &Rule<'_>,
        cells: bool,
        prove: Option<[bool; 2]>,
        across: MergeFaces,
        budget: &mut scx_num::budget::Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Selected, BooleanError> {
        budget.charge(self.work)?;
        let ops = Operands {
            a: self.left.get(),
            b: self.tool.get(),
        };
        let labels = Labels {
            cells: self.cells.as_ref(),
            tool: self.bit,
        };
        // A wall the selection pinches at a tangent contact of stages asked for no one
        // selection (a merge kept for several, [`Merged::select`]): the stages again, the pair
        // answered by its mouth (PF2786, [`crate::mouth`]). A merge asked for this selection
        // ([`merge_for`]) opened it already.
        // perf: stages 1 to 4 twice, only for a selection from a shared merge that pinches a
        // wall at a plane's tangent contact with a cylinder or sphere (refused or four fins
        // before); else two feet per such tangent contact.
        let meet = match crate::mouth::Pinch::of(rule) {
            Some(pinch)
                if self.cells.is_none()
                    && self.asked != Some(pinch)
                    && crate::mouth::pinches(ops, &meet.ff, pinch, budget, cx.stop)? =>
            {
                let mut sampling = Sampling::new(cx.settings.proofs).promoting(cx.promotes());
                let (mut again, _) = meet_sampling(
                    ops,
                    &Incidences::NONE,
                    Some(pinch),
                    *cx.doc,
                    cx.settings.proofs,
                    &mut sampling,
                    budget,
                    cx.stop,
                )
                .map_err(|e| sampling.refused(cx, e))?;
                again.sampled.extend(meet.sampled.iter().cloned());
                again
            }
            _ => meet,
        };
        let built = build(
            ops,
            meet.imprinted,
            &meet.ff,
            &meet.classes,
            rule,
            labels,
            cells,
            across,
            cx.promotes(),
            *cx.doc,
            budget,
            cx.stop,
            cx.trace,
        )
        .map_err(|e| {
            if self.count > 2 {
                e.at_step(self.last)
            } else {
                e
            }
        })?;
        crate::corner_strip::guard(meet.ff.folded, &built.body, budget, cx.stop).map_err(|e| {
            if self.count > 2 {
                e.at_step(self.last)
            } else {
                e
            }
        })?;
        let proof = prove
            .filter(|_| self.count == 2 && self.changes.is_none())
            .map(|[a, b]| {
                let inherit = [a && !self.drawn[0], b && !self.drawn[1]];
                crate::proof::proved(
                    &built.body,
                    ops,
                    &built.origins,
                    &meet.ff,
                    &meet.asked,
                    &meet.sampled,
                    inherit,
                )
            });
        let before = self.changes.clone().or_else(|| self.first.clone());
        let changes = compose(before, built.changes, &built.body, self.last);
        let (mut body, mut warnings) = (built.body, built.warnings);
        let taken: Vec<_> = (self.sampled.iter().map(|t| (t, false)))
            .chain(meet.sampled.iter().map(|t| (t, true)))
            .collect();
        crate::boolean::record_sampled(
            &mut body,
            &mut warnings,
            &taken,
            (&built.origins, &built.bystanders),
            cx,
        );
        Ok((
            Done::new(
                body,
                changes,
                Report::new(warnings, Vec::new(), built.raised, budget.used()),
            ),
            built.cells,
            proof,
        ))
    }
}
