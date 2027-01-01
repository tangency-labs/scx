// Written for solidcorex. Apache-2.0.
//! The curve an edge's two faces meet in, kept on the body ([`Brep::edge_meeting`], row
//! `PF5548`).
//!
//! An edge carries a curve fitted to its faces' meeting. A chamfer held from the edge needs the
//! meeting itself, with its curvature, which `scx-blend` writes from the faces
//! (`trace::rim`). One blend plans the same
//! body more than once and judges its cuts apart, so the curve is kept where they all find it:
//! on the body, whose faces and edges it is a function of, with what it was asked for. As every
//! cell of a body it is shared by the body's clones, a body made by an edit starts without it,
//! and it changes no answer, only when it is worked out. The type is plain data, below
//! `scx-blend`, as [`ContractProof`](crate::ContractProof) is below `scx-check`.

use std::collections::BTreeMap;
use std::sync::{Arc, Mutex};

use scx_curve::Curve;

use crate::brep::Brep;
use crate::id::EdgeId;

/// What was asked of an edge's meeting, and the answer.
#[derive(Debug, Clone)]
pub struct EdgeMeeting {
    /// The edge's parameters it was asked over.
    pub over: [f64; 2],
    /// The depth (mm) it was written for.
    pub depth: f64,
    /// The curve; `None` where the edge's own defines it.
    pub curve: Option<Curve>,
    /// How far it was measured from the faces' own meeting at the stations between its places
    /// (`Owed::RimBetween`).
    pub off: Option<MeetingOff>,
    /// The work writing it was charged: a reader charges the same, so what a budget buys does
    /// not depend on who asked first.
    pub work: u64,
}

/// How far an edge's meeting was measured from its faces' own, the most of what was read.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MeetingOff {
    /// The distance (mm).
    pub distance: f64,
    /// The sine of the angle between the directions.
    pub turn: f64,
    /// The length of the curvature vectors' difference (1/mm).
    pub bend: f64,
    /// Whether that is over the aim it was written for somewhere it could be written no closer.
    pub missed: bool,
}

/// Whether the wedge between an edge's two faces was proved to keep its side all along it, as
/// `scx-blend` asks of a chamfer held from the edge (`wedge::keeps_side`): a function of the body and
/// the edge alone, asked again for every section read alone.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EdgeSide {
    /// Whether the crease closes at an end of it, where the side is kept.
    pub closes: Result<bool, EdgeTurn>,
    /// The work proving it was charged: a reader charges the same ([`EdgeMeeting::work`]).
    pub work: u64,
}

/// Where the wedge along an edge was not proved to keep its side.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EdgeTurn {
    /// The edge's parameters.
    pub over: [f64; 2],
    /// Whether it is proved to turn over there.
    pub turns: bool,
}

/// The sides kept of a body's edges.
pub(crate) type Sides = Mutex<BTreeMap<EdgeId, EdgeSide>>;

/// The meetings kept of a body's edges, the last asked for of each.
pub(crate) type Meetings = Mutex<BTreeMap<EdgeId, Arc<EdgeMeeting>>>;

impl Brep {
    /// The meeting kept of edge `e` ([`Brep::keep_edge_meeting`]) where it was asked over
    /// `over` at `depth`, both to the bit.
    #[must_use]
    pub fn edge_meeting(&self, e: EdgeId, over: [f64; 2], depth: f64) -> Option<Arc<EdgeMeeting>> {
        let kept = self.meetings().lock().ok()?.get(&e).cloned()?;
        (kept.over == over && kept.depth == depth).then_some(kept)
    }

    /// Keeps `meeting` of edge `e`, which must be a function of this body and of what
    /// `meeting` says was asked, in place of one kept for another span or depth.
    pub fn keep_edge_meeting(&self, e: EdgeId, meeting: EdgeMeeting) {
        if let Ok(mut kept) = self.meetings().lock() {
            kept.insert(e, Arc::new(meeting));
        }
    }

    /// The side kept of edge `e` ([`Brep::keep_edge_side`]).
    #[must_use]
    pub fn edge_side(&self, e: EdgeId) -> Option<EdgeSide> {
        self.sides().lock().ok()?.get(&e).copied()
    }

    /// Keeps `side` of edge `e`, which must be a function of this body alone.
    pub fn keep_edge_side(&self, e: EdgeId, side: EdgeSide) {
        if let Ok(mut kept) = self.sides().lock() {
            kept.insert(e, side);
        }
    }
}
