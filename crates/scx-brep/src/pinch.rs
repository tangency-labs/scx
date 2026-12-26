// Written for solidcorex. Apache-2.0.
//! Where a body touches itself at a vertex alone: the pass behind the full check's
//! `vertex_not_manifold` ([`pinched`]) and the one behind an operation's
//! [`WarningKind::Pinched`] ([`touches`], row `PF8581`).
//!
//! The faces round a vertex form its *link*: a node for each end of an edge there (an edge, and
//! which of its two ends) and an arc for each corner of a face (a use ending at the vertex, and the
//! next use of its loop that is not a collapsed point, which joins the two nodes the corner
//! touches). One block's corner is a circle, a sheet's border vertex a path, a cone's apex a loop
//! on one node: each is one piece. Two solids that touch at one vertex, two sheets that meet at
//! one, and a face that touches itself at one are two.
//!
//! The two passes differ in what else counts as a piece:
//!
//! - a wire edge ending at a corner is one for the check, and none for the warning: nothing touches
//!   by surprise where a wire was asked for;
//! - a point loop, a vertex inside a face, is one for the warning: a ball resting on a plate touches
//!   it whichever of the two has an edge there. The check passes such a vertex, whose faces are each
//!   whole there (`PF3336`).
//!
//! Records only: no geometry, no budget, one walk over the uses.

use scx_num::frame::Sense;
use scx_num::vector3d::Point3;

use crate::check::Sets;
use crate::op::{Mm, Warning, WarningKind};
use crate::table::Id;
use crate::{Brep, EdgeShape, Entity, Use, VertexId};

/// A vertex whose link is in more than one piece.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Pinch {
    /// The vertex.
    pub vertex: VertexId,
    /// The pieces its link falls into, at least two.
    pub pieces: usize,
}

/// The node of the end of the use's edge that the use starts at, or ends at: two an edge.
fn node(u: Use<'_>, end_of_use: bool) -> usize {
    let end = match (u.sense(), end_of_use) {
        (Sense::Forward, false) | (Sense::Reversed, true) => 0,
        (Sense::Forward, true) | (Sense::Reversed, false) => 1,
    };
    2 * u.edge().id().slot() + end
}

/// What is asked of a link.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Asked {
    /// The check's question: wires are pieces, point loops are not.
    Manifold,
    /// The warning's: point loops are pieces, wires are not.
    Touch,
}

/// The vertices whose link is not connected, in id order. A vertex with no corner (a wire's
/// or a lone one) is not examined.
#[must_use]
pub fn pinched(body: &Brep) -> Vec<Pinch> {
    links(body, Asked::Manifold)
}

/// The vertices of `body` at which it touches itself there alone, in id order: as [`pinched`], a
/// vertex inside a face counted as a piece and a wire not (see the [module](self)).
fn touches(body: &Brep) -> Vec<Pinch> {
    links(body, Asked::Touch)
}

/// A link's pieces are its nodes less the arcs that join two pieces, and no node or arc belongs to
/// two links (an edge's end is at one vertex), so one walk counts them all.
fn links(body: &Brep, asked: Asked) -> Vec<Pinch> {
    let mut sets = Sets::new(2 * body.edge_slots());
    let mut seen = vec![false; 2 * body.edge_slots()];
    // the pieces so far of each vertex with a corner
    let mut pieces = vec![0_usize; body.vertex_slots()];
    let mut count = |v: VertexId, nodes: [usize; 2]| {
        let Some(of) = pieces.get_mut(v.slot()) else {
            return;
        };
        for n in nodes {
            if let Some(seen) = seen.get_mut(n)
                && !core::mem::replace(seen, true)
            {
                *of += 1;
            }
        }
        let [a, b] = nodes;
        if a != b && sets.join(a, b) {
            *of -= 1;
        }
    };
    for f in body.faces() {
        for lp in f.loops() {
            // Collapsed uses sit at one vertex: a corner joins the uses either side of them.
            let mut kept = lp
                .uses()
                .filter(|u| !matches!(u.edge().shape(), EdgeShape::Collapsed));
            let Some(first) = kept.next() else {
                if asked == Asked::Touch
                    && let Some(u) = lp.uses().next()
                {
                    count(u.end().id(), [node(u, false); 2]);
                }
                continue;
            };
            let mut last = first;
            for u in kept.chain([first]) {
                count(last.end().id(), [node(last, true), node(u, false)]);
                last = u;
            }
        }
    }
    if asked == Asked::Manifold {
        for e in body.shells().flat_map(crate::Shell::wires) {
            if !matches!(e.shape(), EdgeShape::Collapsed) {
                for v in e.ends() {
                    // a vertex with no corner has no link to be in pieces
                    if let Some(of) = pieces.get_mut(v.slot()).filter(|of| **of > 0) {
                        *of += 1;
                    }
                }
            }
        }
    }
    body.vertices()
        .filter_map(|v| {
            let pieces = pieces.get(v.id().slot()).copied()?;
            (pieces > 1).then_some(Pinch {
                vertex: v.id(),
                pieces,
            })
        })
        .collect()
}

/// A touch and where it is: its pieces, its point and how far from there the vertex may be.
struct Placed {
    vertex: VertexId,
    pieces: usize,
    at: Point3,
    reach: f64,
}

fn placed(body: &Brep) -> impl Iterator<Item = Placed> + '_ {
    let zone = body.resolution().zone().mm();
    touches(body).into_iter().filter_map(move |t| {
        let v = body.vertex(t.vertex)?;
        Some(Placed {
            vertex: t.vertex,
            pieces: t.pieces,
            at: v.point(),
            reach: v.accuracy().map_or(zone, |a| a.acc.length().mm().max(zone)),
        })
    })
}

impl Placed {
    fn warning(&self) -> Warning {
        Warning {
            entity: Entity::Vertex(self.vertex),
            kind: WarningKind::Pinched {
                at: [self.at.x, self.at.y, self.at.z].map(Mm::new),
            },
        }
    }
}

const fn says_pinched(w: &Warning) -> bool {
    matches!(w.kind, WarningKind::Pinched { .. })
}

/// `warnings` with its [`WarningKind::Pinched`] ones made those of `body`, an operation on
/// `operands`: one for each vertex at which it touches itself alone and none of `operands` did. A
/// touch is an operand's own where that has one with at least as many pieces and the two points are
/// no further apart than the larger reach, each vertex's being its recorded accuracy, the
/// resolution's zone at the least.
///
/// The operands are walked only where the result has such a vertex. Each of its touches is then held
/// against each of theirs: quadratic where both have many.
pub(crate) fn say(warnings: &mut Vec<Warning>, body: &Brep, operands: &[&Brep]) {
    warnings.retain(|w| !says_pinched(w));
    let now: Vec<Placed> = placed(body).collect();
    if now.is_empty() {
        return;
    }
    let had: Vec<Placed> = operands.iter().flat_map(|b| placed(b)).collect();
    warnings.extend(now.iter().filter_map(|t| {
        let old = had
            .iter()
            .any(|h| h.pieces >= t.pieces && h.at.distance(t.at) <= h.reach.max(t.reach));
        (!old).then(|| t.warning())
    }));
    warnings.sort();
}

/// Settles the [`WarningKind::Pinched`] warnings an operation's steps gave on its last body: each
/// is kept once under the vertex `body` has at that place, and one whose place touches nothing any
/// more (a later step filled it or cut it away) goes. No walk where there is none.
///
/// The place is where the step said it: a step that moves the body carries no warning along, and one
/// still true at the new place goes too. An operation that moves its result asks [`say`] at the end.
pub(crate) fn settle(warnings: &mut Vec<Warning>, body: &Brep) {
    let said: Vec<Point3> = warnings
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::Pinched { at } => {
                let [x, y, z] = at.map(Mm::mm);
                Some(Point3::new(x, y, z))
            }
            _ => None,
        })
        .collect();
    if said.is_empty() {
        return;
    }
    warnings.retain(|w| !says_pinched(w));
    warnings.extend(placed(body).filter_map(|t| {
        said.iter()
            .any(|p| p.distance(t.at) <= t.reach)
            .then(|| t.warning())
    }));
    warnings.sort();
}
