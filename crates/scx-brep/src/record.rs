// Written for solidcorex. Apache-2.0.
//! The records (01 §2.1, C4): what a body stores per entity, geometry by value.
//!
//! Every record is `#[non_exhaustive]` with public fields: read anywhere, built only by its
//! constructor and written only through a [`Draft`](crate::Draft), whose mutable accessors
//! keep the cell rules (01 §3.2). No record holds a pointer to another: references are ids.
//!
//! Orientation, kept from the pin's stored form (`solidcore-record/src/brep.rs`, READ):
//!
//! - A face's loops are taken about its surface's natural normal. The outer loop runs
//!   counter-clockwise in uv seen from the front, the inner loops clockwise.
//! - A use's pcurve runs over the edge's own interval, min to max, whatever the use's sense.
//! - An edge's fins are in radial order: counter-clockwise about the edge's direction (the
//!   right-hand rule).
//!
//! Accuracy (01 §4.1): an edge's, a vertex's and a use's recorded bound are each an
//! `Option<Arc<Recorded>>`. `None` on a use means its pcurve is exact on the surface, up to
//! rounding; on an edge or a vertex, "within the resolution stamped on the body" (01 §2.1). The
//! `Arc` keeps the common `None` at 8 bytes: a `Recorded` is 72, which inline would nearly
//! double a use record. A face has no stored accuracy: it is derived from its uses' pcurve
//! bounds on each read ([`Face::accuracy`](crate::Face::accuracy)); its edges' and vertices'
//! own records stay theirs (research 98).

use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::cells::{EdgeCells, FaceCells};
use crate::id::{EdgeId, FaceId, RegionId, ShellId, VertexId};

/// A region: a volume, solid or void. [`RegionId::OUTSIDE`] is never solid.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct RegionRecord {
    /// Whether the region is material.
    pub solid: bool,
}

impl RegionRecord {
    /// A region, solid or void.
    #[must_use]
    pub const fn new(solid: bool) -> Self {
        Self { solid }
    }
}

/// A shell: the region it bounds, its wire edges and its lone vertices. Its face sides are
/// the faces whose `sides` name it; they are found, not stored, so that a face's sides are
/// the one record of which shell it bounds.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct ShellRecord {
    /// The region the shell bounds.
    pub region: RegionId,
    /// Edges in the shell with no face: their adjacency is empty.
    pub wires: Vec<EdgeId>,
    /// Vertices in the shell on no edge.
    pub lone_vertices: Vec<VertexId>,
}

impl ShellRecord {
    /// A shell bounding `region`, with no wires or lone vertices.
    #[must_use]
    pub const fn new(region: RegionId) -> Self {
        Self {
            region,
            wires: Vec::new(),
            lone_vertices: Vec::new(),
        }
    }
}

/// Which side of a face: the front is the side its surface's natural normal points into.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum FaceSide {
    /// The side the natural normal points into.
    Front,
    /// The other side.
    Back,
}

impl FaceSide {
    /// The other side.
    #[must_use]
    pub const fn other(self) -> Self {
        match self {
            Self::Front => Self::Back,
            Self::Back => Self::Front,
        }
    }

    /// Both sides, front first: the order of [`FaceRecord::sides`].
    pub const BOTH: [Self; 2] = [Self::Front, Self::Back];
}

/// A face: its surface, the shell on each side, and its loops. Two records are equal on
/// those: where the face was made ([`MadeOver`]) is its history, as its cells are caches.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct FaceRecord {
    /// The surface, by value; its sense fixes the natural normal.
    pub surface: Surface,
    /// The shell on each side: front, then back.
    pub sides: [ShellId; 2],
    /// The loops: the outer loop first, when the face has one.
    pub loops: Vec<LoopRecord>,
    /// Where the face was made on its surface, kept as it is cut down ([`MadeOver`]); `None`
    /// for a face never written since it was made. Read through [`FaceRecord::made_box`].
    pub made_over: Option<Arc<MadeOver>>,
    pub(crate) cells: FaceCells,
}

impl PartialEq for FaceRecord {
    fn eq(&self, other: &Self) -> bool {
        self.surface == other.surface && self.sides == other.sides && self.loops == other.loops
    }
}

impl FaceRecord {
    /// A face on `surface` with `sides` (front, back) and `loops`.
    #[must_use]
    pub fn new(surface: Surface, sides: [ShellId; 2], loops: Vec<LoopRecord>) -> Self {
        Self {
            surface,
            sides,
            loops,
            made_over: None,
            cells: FaceCells::default(),
        }
    }

    /// The uv box the face was made over on its surface ([`MadeOver`]), where it is still
    /// on that surface; `None` otherwise, or where none is kept.
    #[must_use]
    pub fn made_box(&self) -> Option<Extent2d> {
        self.made_over
            .as_deref()
            .filter(|m| m.surface == self.surface)
            .map(|m| m.uv)
    }

    /// The shell on `side`.
    #[must_use]
    pub const fn side(&self, side: FaceSide) -> ShellId {
        match side {
            FaceSide::Front => self.sides[0],
            FaceSide::Back => self.sides[1],
        }
    }
}

/// The uv box a face was made over on an analytic surface, the surface with it: the pin's
/// surface domain, the face its surface was created for (a block's side before its edges are
/// rounded), which its extension grows from (`SmFeatureExecutive::ExtSurfaceRebuild`'s
/// `extended_sides` over every side). A draft's finish keeps it on a face written while it
/// stays on the same surface, and on each piece of its split ([`Draft::finish`]): the face's
/// region before that first write, or the box it already kept. A transform maps it. It is
/// the face's history, not its shape: no check, compare, cell or record file reads it; only a
/// deletion's extended closure grows its rings from it (row PF4971).
///
/// [`Draft::finish`]: crate::Draft::finish
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct MadeOver {
    /// The surface the box is on; the box is the face's only while the face is on it.
    pub surface: Surface,
    /// The box, in the surface's uv.
    pub uv: Extent2d,
}

impl MadeOver {
    /// The box `uv` on `surface`.
    #[must_use]
    pub const fn new(surface: Surface, uv: Extent2d) -> Self {
        Self { surface, uv }
    }
}

/// A loop: a closed cycle of uses, each ending where the next starts.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct LoopRecord {
    /// The uses, in order.
    pub uses: Vec<EdgeUse>,
}

impl LoopRecord {
    /// A loop of `uses`.
    #[must_use]
    pub const fn new(uses: Vec<EdgeUse>) -> Self {
        Self { uses }
    }

    /// The uses, by index in order, that undo each other in pairs: one edge run both ways along the
    /// same pcurve (a slit). What is summed along the loop, its signed area and how often it winds
    /// about a place, has nothing of the two, wherever in the loop they stand. The steps over the
    /// gaps at their ends are the loop's own and stay: a slit's foot is a corner of it.
    pub(crate) fn undone(&self) -> Vec<usize> {
        let runs = |u: &EdgeUse| matches!(u.geom, UseGeom::Pcurve { .. });
        let mut by_edge: Vec<usize> = (0..self.uses.len()).collect();
        let edge = |&i: &usize| self.uses.get(i).map(|u| u.edge);
        by_edge.sort_by_key(edge);
        let mut undone = Vec::new();
        for group in by_edge.chunk_by(|a, b| edge(a) == edge(b)) {
            // Those of the edge's uses not paired yet.
            let mut open: Vec<(usize, &EdgeUse)> = Vec::new();
            for &i in group {
                let Some(u) = self.uses.get(i).filter(|u| runs(u)) else {
                    continue;
                };
                let back = |(_, o): &(usize, &EdgeUse)| o.sense != u.sense && o.geom == u.geom;
                if let Some(at) = open.iter().position(back) {
                    undone.extend([open.swap_remove(at).0, i]);
                } else {
                    open.push((i, u));
                }
            }
        }
        undone.sort_unstable();
        undone
    }
}

/// One pass of a face's loop along an edge: the edge, which way, and its image in the
/// face's uv. A seam edge has two uses in one face, of opposite sense.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct EdgeUse {
    /// The edge.
    pub edge: EdgeId,
    /// Whether the loop runs with the edge's direction or against it.
    pub sense: Sense,
    /// The edge's image in the face's uv.
    pub geom: UseGeom,
    /// A bound on the distance from the pcurve lifted onto the surface to the edge's
    /// curve at the same parameter, over the whole use. With `None` the writer promises
    /// they agree up to rounding. Even a gap inside the body's resolution needs a bound.
    ///
    /// Area and volume close every face onto this edge if any use of it has a bound, or
    /// the edge an accuracy of its own. If all omit it, a gap can leave a strip out of
    /// both integrals (01 §2.1).
    pub bound: Option<Arc<Recorded>>,
}

impl EdgeUse {
    /// A use of `edge` in `sense` with image `geom`. Leaves [`Self::bound`] at `None`:
    /// the image must lift onto the edge up to rounding. Otherwise set the bound
    /// before finishing, or area and volume can miss the strip between them.
    #[must_use]
    pub const fn new(edge: EdgeId, sense: Sense, geom: UseGeom) -> Self {
        Self {
            edge,
            sense,
            geom,
            bound: None,
        }
    }
}

/// A use's image in its face's uv.
#[derive(Debug, Clone, PartialEq)]
pub enum UseGeom {
    /// A pcurve over the edge's own interval.
    Pcurve {
        /// The curve in uv.
        curve: Curve2,
        /// Its parameter interval, the edge's.
        interval: Extent1d,
    },
    /// A point: the use of a collapsed edge (a lone vertex inside a face, or a pole).
    Point(Point2),
}

/// An edge's shape (63 D8): a curve over an interval, or collapsed to its vertex.
#[derive(Debug, Clone, PartialEq)]
pub enum EdgeShape {
    /// A curve over a finite interval.
    Curve {
        /// The curve.
        curve: Curve,
        /// The interval of it the edge runs over, start to end.
        interval: Extent1d,
    },
    /// No curve: the edge is collapsed to a point, its two ends the same vertex.
    Collapsed,
}

/// An edge's geometry part: its shape, end vertices and accuracy. A write to it resets its
/// own cells; no face's cell reads it.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct EdgeGeom {
    /// The shape.
    pub shape: EdgeShape,
    /// The start and end vertices; the same vertex for a closed or collapsed edge.
    pub ends: [VertexId; 2],
    /// The edge's recorded accuracy; `None` within the body's resolution.
    pub accuracy: Option<Arc<Recorded>>,
    pub(crate) cells: EdgeCells,
}

impl EdgeGeom {
    /// An edge of `shape` from `ends[0]` to `ends[1]`, within the resolution.
    #[must_use]
    pub fn new(shape: EdgeShape, ends: [VertexId; 2]) -> Self {
        Self {
            shape,
            ends,
            accuracy: None,
            cells: EdgeCells::default(),
        }
    }

    /// The vertex a use in `sense` starts at.
    #[must_use]
    pub const fn start(&self, sense: Sense) -> VertexId {
        match sense {
            Sense::Forward => self.ends[0],
            Sense::Reversed => self.ends[1],
        }
    }

    /// The vertex a use in `sense` ends at.
    #[must_use]
    pub const fn end(&self, sense: Sense) -> VertexId {
        self.start(sense.reversed())
    }
}

/// One face's pass through an edge, in the edge's radial order: the face and the sense of
/// its use. A seam lists its face twice, once per sense.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Fin {
    /// The face.
    pub face: FaceId,
    /// The sense of the face's use of the edge.
    pub sense: Sense,
}

impl Fin {
    /// The pass of `face`'s use in `sense`.
    #[must_use]
    pub const fn new(face: FaceId, sense: Sense) -> Self {
        Self { face, sense }
    }
}

/// An edge's adjacency part: its fins in radial order. A wire edge has none. A write to it
/// resets no cell, so a merge can reorder fins without touching geometry.
#[derive(Debug, Clone, Default, PartialEq)]
#[non_exhaustive]
pub struct EdgeAdj {
    /// The fins, counter-clockwise about the edge's direction.
    pub fins: Vec<Fin>,
}

/// A vertex: its point and accuracy. A write to it resets no cell.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct VertexRecord {
    /// The point.
    pub point: Point3,
    /// The vertex's recorded accuracy; `None` within the body's resolution.
    pub accuracy: Option<Arc<Recorded>>,
}

impl VertexRecord {
    /// A vertex at `point`, within the resolution.
    #[must_use]
    pub const fn new(point: Point3) -> Self {
        Self {
            point,
            accuracy: None,
        }
    }
}

impl crate::Located for Fin {
    fn loci(&self) -> Vec<crate::Locus> {
        self.face.loci()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ends_follow_the_sense() {
        let (a, b) = (VertexId::from_raw(1), VertexId::from_raw(2));
        let g = EdgeGeom::new(EdgeShape::Collapsed, [a, b]);
        assert_eq!((g.start(Sense::Forward), g.end(Sense::Forward)), (a, b));
        assert_eq!((g.start(Sense::Reversed), g.end(Sense::Reversed)), (b, a));
        assert_eq!(FaceSide::Front.other(), FaceSide::Back);
    }
}
