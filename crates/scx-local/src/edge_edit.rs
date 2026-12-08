// Written for solidcorex. Apache-2.0.
//! Single edits of a body's edges (the pin's `SmBrep::MakeVertexSplitEdge` and
//! `MakeEdgeInFace`/`MakeEdgeInFaceWithVU`, `brep::p5`/`brep::p9`):
//!
//! - [`split_edge`]: an edge cut in two at a parameter of its curve by a new vertex there
//!   ([`Draft::split_edge`](scx_brep::Draft::split_edge)): each face's use of it becomes two
//!   uses in a row over the same pcurve, so no uv curve is split by hand. A parameter whose
//!   point is within the reach of an end vertex (its recorded accuracy, at least the zone)
//!   is that vertex: nothing is cut and the vertex is returned, the start before the end, as
//!   the pin returns its nearby end with `SM_ERR`.
//! - [`make_edge_in_face`]: a new edge on a face from one of its vertices to another along a
//!   given curve, the face split where the edge closes a loop, or slit where it joins two
//!   loops or runs into the face's own loop without closing one: the curve over its span
//!   imprinted on the face ([`imprint_curves`]), its ends first proved to be the two vertices.
//!
//! Differences from the pin. The pin's near-end test samples the two pieces' lengths (at 2
//! and then 10 points) against the edge's tolerance; here the split point's distance to the
//! end vertex decides, against the vertex's reach, which is the rule a draft's finish uses to
//! tell two points apart. The pin's `MakeEdgeInFace` adds the one edge and trusts it not to
//! cross the face's boundary; the imprint here cuts it where it does, so a curve that crosses
//! an edge gives one edge per stretch, each its own region's boundary.

use core::fmt;
use std::borrow::Cow;

use scx_boolean::{BooleanError, Cut, imprint_curves};
use scx_brep::op::{Cx, Done, Outcome, Report};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, SplitError, VertexId};
use scx_curve::Curve;
use scx_num::cert::Recorded;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;

use crate::error::{LocalDefect, LocalError};
use crate::remove::NoItems;

/// Why an edge edit is refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EdgeEditRefusal {
    /// The body has no such edge.
    NoEdge,
    /// The body has no such face.
    NoFace,
    /// The body has no such vertex, or the face does not pass it.
    NoVertex,
    /// The edge has no curve: it is collapsed to its vertex.
    NoCurve,
    /// A parameter is not a finite number.
    NotFinite,
    /// The parameter is outside the edge's interval.
    NotOnEdge,
    /// An end of the curve over its span is not at the vertex given for it.
    EndsApart,
}

impl fmt::Display for EdgeEditRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NoEdge => "no such edge in the body",
            Self::NoFace => "no such face in the body",
            Self::NoVertex => "no such vertex on the face",
            Self::NoCurve => "the edge has no curve",
            Self::NotFinite => "a parameter is not a finite number",
            Self::NotOnEdge => "the parameter is outside the edge",
            Self::EndsApart => "an end of the curve is not at its vertex",
        })
    }
}

/// Where an edge was split.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SplitAt {
    /// The edge was cut: the new vertex, and the new edge from it to the old end.
    Made {
        /// The new vertex.
        vertex: VertexId,
        /// The new edge.
        edge: EdgeId,
    },
    /// The point is this end vertex of the edge: nothing was cut.
    End(VertexId),
}

/// The body with an edge split, and where.
#[derive(Debug, Clone)]
pub struct EdgeSplit {
    /// The body, what changed and the work done.
    pub done: Done<NoItems>,
    /// Where the edge was split.
    pub at: SplitAt,
}

impl Outcome for EdgeSplit {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// `edge` of `body` cut at its curve's parameter `t` (module docs), built in `body.edit()`.
///
/// # Errors
///
/// - [`EdgeEditRefusal`] (as [`LocalRefusal::EdgeEdit`](crate::LocalRefusal::EdgeEdit)): no such edge, a collapsed edge, a
///   parameter not finite or outside the edge.
/// - [`LocalDefect`]: a table full, or the cut body not finishing.
pub fn split_edge(
    body: &Brep,
    edge: EdgeId,
    t: f64,
    cx: &mut Cx<'_>,
) -> Result<EdgeSplit, LocalError> {
    let Some(e) = body.edge(edge) else {
        return Err(EdgeEditRefusal::NoEdge.into());
    };
    if !t.is_finite() {
        return Err(EdgeEditRefusal::NotFinite.into());
    }
    let EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
        return Err(EdgeEditRefusal::NoCurve.into());
    };
    if !interval.contains_value(t, 0.0) {
        return Err(EdgeEditRefusal::NotOnEdge.into());
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let zone = body.resolution().zone().mm();
    let p = curve.point(t);
    for v in e.ends() {
        let vx = body
            .vertex(v)
            .ok_or_else(|| LocalDefect::Absent(scx_brep::Absent { entity: v.into() }))?;
        if p.distance(vx.point()) <= reach(vx.accuracy(), zone) {
            return Ok(EdgeSplit {
                done: Done::new(body.clone(), Changes::default(), Report::empty(0)),
                at: SplitAt::End(v),
            });
        }
    }
    let mut draft = body.edit();
    let (vertex, new) = draft.split_edge(edge, t).map_err(|e| match e {
        SplitError::Full(t) => LocalError::Defect(LocalDefect::Full(t)),
        SplitError::Absent(a) => LocalError::Defect(LocalDefect::Absent(a)),
        // Both read above from the body the draft was made of.
        SplitError::NoCurve { .. } => EdgeEditRefusal::NoCurve.into(),
        // `NotInside`, and any refusal of the parameter a later draft adds.
        _ => EdgeEditRefusal::NotOnEdge.into(),
    })?;
    let (out, changes) = draft
        .finish(cx.doc)
        .map_err(|u| LocalError::Defect(LocalDefect::Finish(u.cause)))?;
    Ok(EdgeSplit {
        done: Done::new(out, changes, Report::empty(0)),
        at: SplitAt::Made { vertex, edge: new },
    })
}

/// A vertex's reach: its recorded accuracy, at least the zone (mm).
fn reach(r: Option<&Recorded>, zone: f64) -> f64 {
    r.map_or(zone, |r| r.acc.reveal_length().mm().max(zone))
}

/// Why an edge was not made in a face.
#[derive(Debug, Clone, PartialEq)]
pub enum EdgeInFaceError {
    /// Refused before the imprint.
    Refused(EdgeEditRefusal),
    /// The imprint of the curve.
    Imprint(BooleanError),
}

impl EdgeInFaceError {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Imprint(e) => e.kind(),
        }
    }
}

impl fmt::Display for EdgeInFaceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(r) => write!(f, "make an edge in a face: {r}"),
            Self::Imprint(e) => write!(f, "make an edge in a face: the imprint: {e}"),
        }
    }
}

impl core::error::Error for EdgeInFaceError {}

impl From<EdgeEditRefusal> for EdgeInFaceError {
    fn from(r: EdgeEditRefusal) -> Self {
        Self::Refused(r)
    }
}

/// The body with an edge made in a face, and the faces the face became.
#[derive(Debug, Clone)]
pub struct EdgeInFace {
    /// The body, what changed and the work done.
    pub done: Done<NoItems>,
    /// The faces the face became, ascending: the face alone where the edge slits it.
    pub faces: Vec<FaceId>,
}

impl Outcome for EdgeInFace {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// A new edge on `face` of `body` from `ends[0]` to `ends[1]` along `curve` over `span`
/// (module docs), built in `body.edit()` by one imprint.
///
/// # Errors
///
/// - [`EdgeEditRefusal`]: no such face, a vertex not on the face, a span not finite, an end
///   of the curve not at its vertex.
/// - [`EdgeInFaceError::Imprint`]: the imprint's own refusals and unsupported cases.
pub fn make_edge_in_face(
    body: &Brep,
    face: FaceId,
    ends: [VertexId; 2],
    curve: Curve,
    span: Extent1d,
    cx: &mut Cx<'_>,
) -> Result<EdgeInFace, EdgeInFaceError> {
    let Some(f) = body.face(face) else {
        return Err(EdgeEditRefusal::NoFace.into());
    };
    if !(span.min().is_finite() && span.max().is_finite()) {
        return Err(EdgeEditRefusal::NotFinite.into());
    }
    let zone = body.resolution().zone().mm();
    let mut at: [Option<(Point3, f64)>; 2] = [None, None];
    for (slot, &v) in at.iter_mut().zip(&ends) {
        if f.uses().any(|u| u.start().id() == v) {
            let vx = body.vertex(v).ok_or(EdgeEditRefusal::NoVertex)?;
            *slot = Some((vx.point(), reach(vx.accuracy(), zone)));
        }
    }
    let [Some(a), Some(b)] = at else {
        return Err(EdgeEditRefusal::NoVertex.into());
    };
    for ((p, r), t) in [(a, span.min()), (b, span.max())] {
        if curve.point(t).distance(p) > r {
            return Err(EdgeEditRefusal::EndsApart.into());
        }
    }
    let made = imprint_curves(body, face, &[Cut::over(curve, span)], cx)
        .map_err(EdgeInFaceError::Imprint)?;
    let faces = made.regions.iter().map(|r| r.face).collect();
    let d = made.done;
    Ok(EdgeInFace {
        done: Done::new(d.body, d.changes, Report::empty(d.report.work)),
        faces,
    })
}
