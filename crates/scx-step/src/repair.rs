// Written for solidcorex. Apache-2.0.
//! Edge lineage and displacement at the importer's accepted repairs.

use std::collections::BTreeSet;

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, need::reach};
use scx_curve::Curve;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_stitch::{Left, Sewn};

/// The operation whose input and output an [`EdgeRepair`] compares.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RepairStage {
    /// Closing gaps between the sheets built face by face.
    Sew,
    /// Joining copies where the body touches itself.
    JoinCopies,
    /// The import-time tolerance heal.
    Heal,
    /// The subsequent curve-cusp heal.
    HealCusps,
}

/// What became of one copy of a source edge at a repair.
///
/// Read for each result piece: `Ambiguous` and `Undecided` go before the other names, so a piece
/// of a split edge may carry one of them instead of `Split`. The pieces of a split are all the
/// rows of one [`stage`](EdgeRepair::stage), [`entity`](EdgeRepair::entity) and
/// [`input`](EdgeRepair::input) together, not those named `Split` alone.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EdgeReference {
    /// The input edge survived, possibly with new geometry.
    Kept,
    /// Another edge now stands for the input.
    Replaced,
    /// One of several pieces, a row for each. No single piece inherits the reference alone.
    Split,
    /// No surviving edge.
    Removed,
    /// The edge was left open among competing partners. None was chosen.
    Ambiguous,
    /// A possible join or split was left undecided.
    Undecided,
}

/// One step in the history of a source edge. Ids are local to the bodies on either side
/// of this step. Follow the file entity through [`Built::edges`](crate::Built::edges)
/// for its final targets and the file's persistent identifier across files.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EdgeRepair {
    /// The source `EDGE_CURVE` (or the assembler's edge key).
    pub entity: u64,
    /// The accepted step.
    pub stage: RepairStage,
    /// The edge before the step.
    pub input: EdgeId,
    /// Its effective accuracy in mm, including the document's resolution.
    pub before: Length,
    /// The edge after the step, absent if removed.
    pub result: Option<EdgeId>,
    /// Its effective accuracy in mm, absent if removed.
    pub after: Option<Length>,
    /// How the result relates to the input, independently of its accuracy.
    pub reference: EdgeReference,
    /// [`edge_deviation`] in mm: `None` if the edge was removed or how far it moved could not be
    /// bounded. An edge whose join was left `Undecided` may well have one.
    pub deviation: Option<Length>,
}

/// A symmetric upper bound in mm on the change of the trimmed curves and their end
/// vertices, independent of stored accuracies. Compare each exchange directly with
/// the original to check a cumulative displacement limit. A changed non-linear curve
/// or a non-finite enclosure gives `None`, never an estimate from samples.
///
/// On segments the difference under a linear correspondence is affine: its norm is
/// bounded by the larger endpoint distance. Either orientation gives a bound.
#[must_use]
pub fn edge_deviation(original: Edge<'_>, current: Edge<'_>) -> Option<Length> {
    let ends = |e: Edge<'_>| [e.start().point(), e.end().point()];
    let (a, b) = (ends(original), ends(current));
    let vertices = if a == b {
        0.0
    } else {
        let enclose = |p: Point3| p.map(Ivl::from);
        apart(a.map(enclose), b.map(enclose))
    };
    let curve = if original.shape() == current.shape() {
        0.0
    } else {
        let segment = |e: Edge<'_>| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Line(line),
                interval,
            } => Some([interval.min(), interval.max()].map(|t| line.point_over(Ivl::from(t)))),
            _ => None,
        };
        apart(segment(original)?, segment(current)?)
    };
    let bound = vertices.max(curve);
    bound.is_finite().then(|| Length::from_mm(bound))
}

fn apart([a, b]: [Point3<Ivl>; 2], [c, d]: [Point3<Ivl>; 2]) -> f64 {
    let distance = |p: Point3<Ivl>, q: Point3<Ivl>| norm3_upper((p - q).to_array().map(Ivl::mag));
    distance(a, c)
        .max(distance(b, d))
        .min(distance(a, d).max(distance(b, c)))
}

/// Observe the same descendants as the entity map, before the input body goes away.
/// A partner can be named only on the other edge's entry in the stitch report.
pub(crate) fn record<'a>(
    before: &'a Brep,
    after: &'a Brep,
    stage: RepairStage,
    sew: Option<&'a Sewn>,
    out: &'a mut Vec<EdgeRepair>,
) -> impl FnMut(u64, EdgeId, &[EdgeId]) + 'a {
    let mut ambiguous = BTreeSet::new();
    let mut undecided = BTreeSet::new();
    if let Some(s) = sew {
        for left in &s.report.left {
            match left {
                Left::Ambiguous { edge, partners } => {
                    ambiguous.insert(*edge);
                    ambiguous.extend(partners.iter().copied());
                }
                Left::Undecided { edge, with, .. } => {
                    undecided.insert(*edge);
                    if let Entity::Edge(id) = with {
                        undecided.insert(*id);
                    }
                }
                _ => {}
            }
        }
    }
    move |entity, input, targets: &[EdgeId]| {
        let Some(old) = before.edge(input) else {
            return;
        };
        let mut row = EdgeRepair {
            entity,
            stage,
            input,
            before: Length::from_mm(reach(old.accuracy(), before.resolution())),
            result: None,
            after: None,
            reference: EdgeReference::Removed,
            deviation: None,
        };
        if targets.is_empty() {
            out.push(row);
        }
        for &id in targets {
            let Some(new) = after.edge(id) else { continue };
            let kept = sew.and_then(|s| s.inputs.get(&id)).copied().unwrap_or(id) == input;
            if sew.is_none()
                && targets.len() == 1
                && kept
                && old.accuracy() == new.accuracy()
                && old.shape() == new.shape()
                && old.start().point() == new.start().point()
                && old.end().point() == new.end().point()
            {
                continue;
            }
            row.reference = if ambiguous.contains(&id) {
                EdgeReference::Ambiguous
            } else if undecided.contains(&id) {
                EdgeReference::Undecided
            } else if targets.len() > 1 {
                EdgeReference::Split
            } else if kept {
                EdgeReference::Kept
            } else {
                EdgeReference::Replaced
            };
            row.result = Some(id);
            row.after = Some(Length::from_mm(reach(new.accuracy(), after.resolution())));
            row.deviation = edge_deviation(old, new);
            out.push(row);
        }
    }
}
