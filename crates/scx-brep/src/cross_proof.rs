// Written for solidcorex. Apache-2.0.
//! Face pairs of a body that the op which built it proved do not cross (research 101,
//! row `PF2597`), handed to the body's check so the check does not ask them again.
//!
//! The check's face-pair question (scx-check's `cross`): do two faces of one body meet
//! anywhere other than along what they share, deeper into both than the pair's coincidence
//! reach? A [`CrossProof`] names the pairs an op answered "no" for at that same reach,
//! from what it computed while building, and why ([`CrossWhy`]). It never says "yes": an op
//! that finds a crossing refuses.
//!
//! **Bound to its values.** A proof holds the body it was proved on (a cheap clone: the
//! tables are shared). The check reads what differs between the body it is given and that
//! one ([`Brep::changed_since`]); a pair with a face that differs, or that sits at an edge
//! or vertex that differs, takes nothing from the proof and is asked as any other pair.
//! A proof handed to another body, or kept past a later edit, costs work and never changes
//! a verdict.
//!
//! **By origin.** An op whose result faces are each a piece of one face it was given (a
//! Boolean) names its pairs by those faces ([`CrossProof::by_origin`]): two pieces of one
//! operand's faces, and the pieces of the operand face pairs it met, without listing every
//! pair of the result.
//!
//! **No sampled answers.** An op names a pair only where its answer for that pair is
//! proved; a pair whose answer rests on a sampled method is left out, to be asked.

use std::collections::{BTreeMap, BTreeSet};

use crate::changes::Operand;

use crate::brep::Brep;
use crate::id::FaceId;

/// Why an op knows a pair does not cross (research 101).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum CrossWhy {
    /// The op intersected the two faces' originals at the check's reach, and every piece
    /// it found inside both is an edge of the result (a Boolean's stage 4: two pieces of
    /// faces of different operands).
    Met,
    /// Both faces are pieces, on the same surfaces, of two faces of one body the op was
    /// given, a pair that body's own check passed (two pieces of one operand's faces).
    Inherited,
}

/// Face pairs of one body proved not to cross, each with why (module doc).
#[derive(Debug, Clone)]
pub struct CrossProof {
    of: Brep,
    pairs: BTreeMap<(FaceId, FaceId), CrossWhy>,
    /// The face of an operand each named face is a piece of, on its surface.
    origins: BTreeMap<FaceId, OperandFace>,
    /// The pairs of operand faces of different operands met, the lower first.
    met: BTreeSet<(OperandFace, OperandFace)>,
    /// The operands whose own pairs hold: bodies the caller's check passed.
    inherited: BTreeSet<Operand>,
}

/// An operand's face, as the origin of a result face ([`CrossProof::by_origin`]).
pub type OperandFace = (Operand, FaceId);

impl CrossProof {
    /// The pairs `pairs` (either order) of `of`, the body as the op returns it. For an op
    /// that answered each pair at the check's own reach while building `of`.
    #[must_use]
    pub fn new(of: &Brep, pairs: impl IntoIterator<Item = ((FaceId, FaceId), CrossWhy)>) -> Self {
        Self {
            of: of.clone(),
            pairs: pairs
                .into_iter()
                .filter(|&((a, b), _)| a != b)
                .map(|((a, b), why)| ((a.min(b), a.max(b)), why))
                .collect(),
            origins: BTreeMap::new(),
            met: BTreeSet::new(),
            inherited: BTreeSet::new(),
        }
    }

    /// The pairs of `of` its faces' origins prove: each face in `origins` is a piece, on the
    /// same surface, of that operand face. Two pieces of faces of one operand in `inherited`
    /// are [`CrossWhy::Inherited`]; pieces of faces of two operands are [`CrossWhy::Met`]
    /// where `met` names the operand faces' pair (either order).
    #[must_use]
    pub fn by_origin(
        of: &Brep,
        origins: BTreeMap<FaceId, OperandFace>,
        met: impl IntoIterator<Item = (OperandFace, OperandFace)>,
        inherited: impl IntoIterator<Item = Operand>,
    ) -> Self {
        Self {
            of: of.clone(),
            pairs: BTreeMap::new(),
            inherited: inherited.into_iter().collect(),
            origins,
            met: met
                .into_iter()
                .filter(|&(p, q)| p.0 != q.0)
                .map(|(p, q)| (p.min(q), p.max(q)))
                .collect(),
        }
    }

    /// The body the pairs were proved on.
    #[must_use]
    pub const fn of(&self) -> &Brep {
        &self.of
    }

    /// Why the pair `(a, b)` (either order) does not cross in [`CrossProof::of`], or `None`
    /// for a pair the proof does not name.
    #[must_use]
    pub fn why(&self, a: FaceId, b: FaceId) -> Option<CrossWhy> {
        if a == b {
            return None;
        }
        if let Some(&why) = self.pairs.get(&(a.min(b), a.max(b))) {
            return Some(why);
        }
        let (&p, &q) = (self.origins.get(&a)?, self.origins.get(&b)?);
        if p.0 == q.0 {
            self.inherited.contains(&p.0).then_some(CrossWhy::Inherited)
        } else {
            self.met
                .contains(&(p.min(q), p.max(q)))
                .then_some(CrossWhy::Met)
        }
    }

    /// The operand face `face` is a piece of, where the proof names one.
    #[must_use]
    pub fn origin(&self, face: FaceId) -> Option<OperandFace> {
        self.origins.get(&face).copied()
    }

    /// Whether no pair is named.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.pairs.is_empty() && self.origins.len() < 2
    }
}
