// Written for solidcorex. Apache-2.0.
//! The Boolean's crossing proof of its result (research 101, row `PF2597`): the face pairs
//! of the result its stages already answered, handed to the check so it does not ask them
//! again.
//!
//! Every result face the build keeps whole from one operand face (not a merge's survivor)
//! is a piece of that face, and is named by it when its surface is that face's own. Two such
//! pieces of one operand's faces are [`CrossWhy::Inherited`](scx_brep::CrossWhy::Inherited):
//! the operand's own pair, which its check passed. Two of different operands are
//! [`CrossWhy::Met`](scx_brep::CrossWhy::Met) where stage 4 answered their faces' pair with a
//! certified answer: every piece of the faces' intersection inside both became an edge.
//!
//! Left out, to be asked by the check (research 101 lists them):
//! - a pair stage 4 answered by the sampled method ([`FaceFace::sampled`]), or with a section
//!   taken by the pin's sampled span test ([`Section::sampled`](crate::faceface::Section));
//! - a coincident pair ([`FaceFace::coincident`]);
//! - a face of an operand bounded by an edge stage 4 placed something on by a sampled or
//!   retried route ([`FaceFace::feet`], `ranged`, `runs`, `retried`, `undecided`), and a face
//!   read as another surface (a coincident pair's `film` above zero);
//! - a pair stage 4 never asked (its operand faces' boxes do not meet).
//!
//! Building it reads only what stage 4 and the build already hold.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, CrossProof, FaceId, OperandFace};

use crate::faceface::FaceFace;
use crate::geom::{Operands, Side};

/// The crossing proof of `body`, built from `ops` with each face's operand face `origins`
/// and stage 4's answers `ff` over the pairs `asked`; each operand's own pairs held where
/// `inherit` says (an operand the caller's check passed, not one built on the way).
pub(crate) fn proved(
    body: &Brep,
    ops: Operands<'_>,
    origins: &BTreeMap<FaceId, (Side, FaceId)>,
    ff: &FaceFace,
    asked: &[(FaceId, FaceId)],
    inherit: [bool; 2],
) -> CrossProof {
    let mut banned: BTreeSet<(Side, FaceId)> = BTreeSet::new();
    for &(side, e) in ff
        .feet
        .iter()
        .chain(&ff.ranged)
        .chain(&ff.runs)
        .chain(&ff.retried)
        .chain(&ff.undecided)
    {
        if let Some(edge) = ops.of(side).edge(e) {
            banned.extend(edge.fins().map(|f| (side, f.face)));
        }
    }
    let mut unmet: BTreeSet<(FaceId, FaceId)> = BTreeSet::new();
    for c in &ff.coincident {
        let [a, b] = c.faces;
        unmet.insert((a, b));
        if c.film > 0.0 {
            banned.insert((Side::A, a));
            banned.insert((Side::B, b));
        }
    }
    unmet.extend(ff.sampled.iter().map(|&([a, b], _)| (a, b)));
    unmet.extend(
        ff.sections
            .iter()
            .filter(|s| s.sampled.is_some())
            .map(|s| (s.faces[0], s.faces[1])),
    );
    let named: BTreeMap<FaceId, OperandFace> = origins
        .iter()
        .filter(|&(&f, &(side, of))| {
            !banned.contains(&(side, of))
                && match (body.face(f), ops.of(side).face(of)) {
                    (Some(piece), Some(whole)) => piece.surface() == whole.surface(),
                    _ => false,
                }
        })
        .map(|(&f, &(side, of))| (f, (side.operand(), of)))
        .collect();
    let met = asked
        .iter()
        .filter(|&&(a, b)| {
            !unmet.contains(&(a, b))
                && !banned.contains(&(Side::A, a))
                && !banned.contains(&(Side::B, b))
        })
        .map(|&(a, b)| ((Side::A.operand(), a), (Side::B.operand(), b)));
    let inherited = Side::BOTH
        .into_iter()
        .zip(inherit)
        .filter_map(|(side, held)| held.then_some(side.operand()));
    CrossProof::by_origin(body, named, met, inherited)
}
