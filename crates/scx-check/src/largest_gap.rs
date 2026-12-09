// Written for solidcorex. Apache-2.0.
//! The largest distance between two points of a body that should coincide (the pin's
//! `eval::agreement::largest_gap`, which ops exposes as `record_check::largest_gap`, #27520):
//! how far its geometry strays from its topology, within its recorded accuracies or past them.
//! SolidCraft reads it as a body's measured accuracy in its comparison table.
//!
//! | pin | scx |
//! |---|---|
//! | `largest_gap(&View) -> Result<Option<Gap>, Mismatch>` over a record | [`largest_gap`] over a [`Brep`], `Option<Gap>`: a body's geometry is always evaluable, and the refusals of the pin's walk (a pcurve on another period, a loop that encloses nothing or runs the wrong way) are the body's own invariants here, checked when it is built |
//! | `Gap { record, what, gap, tolerance }` | [`Gap`] `{ at, gap, accuracy }`, `at` naming the entities and the point ([`GapAt`]) |
//! | `Loop::Vertex`: the vertex projected onto its surface | a use with a point image ([`UseGeom::Point`]): its surface's point there against its vertex |
//!
//! The samples are the pin's: each edge's curve at its ends against its vertices, and each
//! use's image at the edge's start, middle and end lifted onto its face's surface against the
//! edge's curve there (against the vertex for a collapsed edge). A NaN distance is the
//! largest.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UseGeom, VertexId};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::units::Length;
use scx_num::vector3d::Point3;

/// Where along an edge a use's image is lifted.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Along {
    /// At the edge's start.
    Start,
    /// At the middle of its interval.
    Middle,
    /// At its end.
    End,
}

/// The two points [`largest_gap`] measured apart.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GapAt {
    /// An edge's curve at one end against the vertex there.
    EdgeEnd {
        /// The edge.
        edge: EdgeId,
        /// The vertex.
        vertex: VertexId,
    },
    /// A face's use of an edge, its image lifted onto the face's surface, against the edge's
    /// curve (its vertex, for a collapsed edge).
    Use {
        /// The face.
        face: FaceId,
        /// The edge.
        edge: EdgeId,
        /// Where along the edge.
        along: Along,
    },
}

/// A distance [`largest_gap`] measured.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Gap {
    /// Between which points.
    pub at: GapAt,
    /// How far apart (mm); NaN where a point came out not a number.
    pub gap: f64,
    /// The accuracy the body records for it: the edge's and the vertex's, added, for an end;
    /// the use's bound and the edge's for a use. `None` where neither records one (both within
    /// the body's resolution).
    pub accuracy: Option<Length>,
    /// How the gap was found: always [`Basis::Sampled`] owing [`Owed::GapSamples`]. The gap is
    /// the largest of a fixed set of samples (the pin's), a lower bound on the body's true
    /// largest gap and never a bound on it.
    pub basis: Basis,
}

/// The basis of every [`Gap`]: the pin's fixed samples, not a proof.
const SAMPLED: Basis = Basis::Sampled {
    owed: Owed::GapSamples,
};

/// The sum of the recorded accuracies, `None` where none is recorded.
fn added(a: Option<&Recorded>, b: Option<&Recorded>) -> Option<Length> {
    let mm = |r: Option<&Recorded>| r.map(|r| r.acc.length().mm());
    match (mm(a), mm(b)) {
        (None, None) => None,
        (x, y) => Some(Length::from_mm(x.unwrap_or(0.0) + y.unwrap_or(0.0))),
    }
}

/// The largest distance between two points of `body` that should coincide, and where
/// (module docs); `None` for a body with no edge.
#[must_use]
pub fn largest_gap(body: &Brep) -> Option<Gap> {
    let mut largest: Option<Gap> = None;
    let mut keep = |g: Gap| {
        // a NaN gap outranks every number
        let larger = largest.is_none_or(|l| !l.gap.is_nan() && (g.gap.is_nan() || g.gap > l.gap));
        if larger {
            largest = Some(g);
        }
    };
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        for (t, v) in [(interval.min(), e.start()), (interval.max(), e.end())] {
            keep(Gap {
                at: GapAt::EdgeEnd {
                    edge: e.id(),
                    vertex: v.id(),
                },
                gap: curve.point(t).distance(v.point()),
                accuracy: added(e.accuracy(), v.accuracy()),
                basis: SAMPLED,
            });
        }
    }
    for f in body.faces() {
        let surface = f.surface();
        for u in f.uses() {
            let e = u.edge();
            let accuracy = added(u.bound(), e.accuracy());
            let at = |along| GapAt::Use {
                face: f.id(),
                edge: e.id(),
                along,
            };
            let on_edge = |t: f64| -> Point3 {
                match e.shape() {
                    EdgeShape::Curve { curve, .. } => curve.point(t),
                    EdgeShape::Collapsed => e.start().point(),
                }
            };
            match u.geom() {
                UseGeom::Pcurve { curve, interval } => {
                    let (t0, t1) = (interval.min(), interval.max());
                    for (t, along) in [
                        (t0, Along::Start),
                        (0.5 * (t0 + t1), Along::Middle),
                        (t1, Along::End),
                    ] {
                        keep(Gap {
                            at: at(along),
                            gap: surface.point(curve.point(t)).distance(on_edge(t)),
                            accuracy,
                            basis: SAMPLED,
                        });
                    }
                }
                UseGeom::Point(uv) => keep(Gap {
                    at: at(Along::Start),
                    gap: surface.point(*uv).distance(e.start().point()),
                    accuracy,
                    basis: SAMPLED,
                }),
            }
        }
    }
    largest
}
