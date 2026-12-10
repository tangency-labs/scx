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
//! **No sampled answers.** An op names a pair only where its answer for that pair is
//! proved; a pair whose answer rests on a sampled method is left out, to be asked.

use std::collections::BTreeMap;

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
}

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
        self.pairs.get(&(a.min(b), a.max(b))).copied()
    }

    /// The pairs named, the lower id first, in order.
    pub fn pairs(&self) -> impl ExactSizeIterator<Item = ((FaceId, FaceId), CrossWhy)> + '_ {
        self.pairs.iter().map(|(&k, &w)| (k, w))
    }

    /// Whether no pair is named.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.pairs.is_empty()
    }
}
