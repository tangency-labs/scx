// Written for solidcorex. Apache-2.0.
//! The counts of the practice for composite validation properties, one rule for the reader's
//! check and the writer's statement.

use std::collections::BTreeSet;

use super::PlyKind;

/// How far apart two angles are that count as two orientations (radians).
const ANGLE: f64 = 1e-9;

/// One entry of a sequence, as far as it counts.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Entry {
    /// What tells it from another.
    pub ply: usize,
    pub kind: PlyKind,
    pub material: Option<usize>,
    pub angle: Option<f64>,
    pub rosette: Option<usize>,
}

/// What some sequences hold. A ply or core used more than once, as by zones that share it,
/// counts once; a core is no ply. The orientations and rosettes are the plies' alone. The
/// materials are those of every entry but a laminate, whose stock counts in its own table.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Tally {
    pub plies: usize,
    pub cores: usize,
    pub materials: usize,
    pub orientations: usize,
    pub rosettes: usize,
}

pub(crate) fn tally(entries: impl Iterator<Item = Entry>) -> Tally {
    let (mut plies, mut cores) = (BTreeSet::new(), BTreeSet::new());
    let (mut materials, mut rosettes) = (BTreeSet::new(), BTreeSet::new());
    let mut angles = Vec::new();
    for e in entries {
        if e.kind != PlyKind::Laminate {
            materials.extend(e.material);
        }
        match e.kind {
            PlyKind::Core => {
                cores.insert(e.ply);
            }
            PlyKind::Ply | PlyKind::Percentage => {
                plies.insert(e.ply);
                rosettes.extend(e.rosette);
                angles.extend(e.angle);
            }
            PlyKind::FilamentLaminate | PlyKind::Laminate => {}
        }
    }
    angles.sort_by(f64::total_cmp);
    angles.dedup_by(|b, a| *b - *a <= ANGLE);
    Tally {
        plies: plies.len(),
        cores: cores.len(),
        materials: materials.len(),
        orientations: angles.len(),
        rosettes: rosettes.len(),
    }
}
