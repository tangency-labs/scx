// Written for solidcorex. Apache-2.0.
//! Two faces of one closed cylinder or cone that its seam splits apart, joined across the
//! split (the pin's `seam_turn::seam_split` and `seam_turn::join_across_seam`, #23833,
//! #23930; row `PF2226`).
//!
//! In scx a face may cross its surface's seam with no edge there, so scx's own bodies never
//! carry such a split. A body made elsewhere may: the pin splits a face that crosses its
//! surface's seam into two faces on the one surface, the seam's ruling an edge between them,
//! and that split cuts each edge running across the ruling into two pieces (the boss's side
//! face of #23833, the pocket floor's edge along it cut 0.70 mm from the pocket's corner).
//! The split is the surface's parameterisation, not a feature of the body (#2864).
//!
//! [`seam_split`] reads such an edge; [`join_across_seam`] gives both faces their surface
//! turned about its axis into the middle of the widest gap the two faces' other edges leave
//! round it ([`turn_seam`]), merges them across the edge ([`Draft::merge_faces_across`]),
//! and joins the pieces at the edge's two vertices where they run on (the pin's
//! `join_split_ends`, its `join_at`: [`chain::join_inner`]).

use std::collections::BTreeSet;

use scx_surface::Surface;

use super::{
    Hull, SeamError, SeamRoom, chain, hull_of, layout, place, read_body, seam_frame, turn_seam,
};
use crate::brep::Brep;
use crate::document::Document;
use crate::draft::{Draft, EdgeJoin};
use crate::id::{EdgeId, FaceId, VertexId};

/// Two faces of a body on one closed cone or cylinder that its seam splits apart, neither
/// wrapping it ([`seam_split`]): the edge between them, its two vertices, and where the
/// seam goes when they are joined.
#[derive(Debug, Clone, PartialEq)]
pub struct SeamSplit {
    /// The edge between the two faces, on the seam's ruling.
    pub edge: EdgeId,
    /// The two faces, on one surface.
    pub faces: [FaceId; 2],
    /// The edge's two vertices.
    pub ends: [VertexId; 2],
    /// The seam's place in the widest gap the two faces' other edges leave round the axis.
    pub room: SeamRoom,
}

/// What [`join_across_seam`] made.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SplitJoin {
    /// The face that holds both now.
    pub survivor: FaceId,
    /// The face merged into it: gone.
    pub absorbed: FaceId,
    /// The joins of the pieces at the split's two vertices.
    pub joins: Vec<EdgeJoin>,
}

/// Edge `edge` of `body` as a seam split (the pin's `seam_split`): an edge between two
/// faces on one closed cylinder or cone (the same surface value), each bounded without a
/// seam edge of its own (neither wraps the axis), the edge's two vertices on the surface's
/// seam ruling (within their accuracy and the zone), and the two faces' other edges leaving
/// a gap round the axis wide enough to place the seam in ([`place`]). `None` for any other
/// edge: that is not a failure. Reads only.
#[must_use]
pub fn seam_split(body: &Brep, edge: EdgeId) -> Option<SeamSplit> {
    let e = body.edge(edge)?;
    let mut fins = e.fins();
    let (Some(p), Some(q), None) = (fins.next(), fins.next(), fins.next()) else {
        return None;
    };
    let faces = [p.face, q.face];
    if faces[0] == faces[1] {
        return None;
    }
    let surface = body.face(faces[0])?.surface();
    if !matches!(surface, Surface::Cylinder(_) | Surface::Cone(_))
        || body.face(faces[1])?.surface() != surface
    {
        return None;
    }
    let ends = e.ends();
    if ends[0] == ends[1] {
        return None;
    }
    let frame = seam_frame(surface, faces[0]).ok()?;
    let zone = body.resolution().zone().mm();
    // the seam's ruling: u = 0, along the frame's x axis
    let (ruling, across) = (frame.x().as_vec(), frame.y().as_vec());
    for v in ends {
        let vx = body.vertex(v)?;
        let within = vx
            .accuracy()
            .map_or(zone, |a| a.acc.length().mm().max(zone));
        let d = vx.point() - frame.origin();
        if !(d.dot(ruling) > within && d.dot(across).abs() <= within) {
            return None;
        }
    }
    let mut hull = Hull::new();
    for f in faces {
        let read = read_body(body, f).ok()?;
        let lay = layout(&read, &frame);
        if !lay.seams.is_empty() {
            return None;
        }
        let rest: Vec<usize> = read
            .edges
            .iter()
            .enumerate()
            .filter(|(_, x)| x.id != edge)
            .map(|(i, _)| i)
            .collect();
        hull.join(&hull_of(&read, &frame, &rest, 0.0));
    }
    if hull.touches_axis() {
        return None;
    }
    let room = place(&hull, faces[0]).ok()?;
    Some(SeamSplit {
        edge,
        faces,
        ends,
        room,
    })
}

/// The seam split `split` joined in `draft` (the pin's `join_across_seam`): both faces
/// turned as `split.room` places the seam ([`turn_seam`]: their surface and pcurves only,
/// since neither wraps), merged across `split.edge` ([`Draft::merge_faces_across`]), and
/// the pieces at the edge's two vertices joined where they run on ([`chain::join_inner`],
/// the pin's `join_split_ends`).
///
/// # Errors
///
/// [`SeamError`], the draft unchanged: those of the turns; [`SeamError::Join`] where the
/// merge refuses the two faces.
pub fn join_across_seam(
    draft: &mut Draft,
    split: &SeamSplit,
    doc: &Document,
) -> Result<SplitJoin, SeamError> {
    let backup = draft.clone();
    let joined = join_in(draft, split, *doc);
    if joined.is_err() {
        *draft = backup;
    }
    joined
}

fn join_in(draft: &mut Draft, split: &SeamSplit, doc: Document) -> Result<SplitJoin, SeamError> {
    for f in split.faces {
        turn_seam(draft, f, &split.room, &doc)?;
    }
    let merge = draft
        .merge_faces_across(split.edge, &BTreeSet::new(), &doc)
        .map_err(|cause| SeamError::Join {
            face: split.faces[0],
            cause,
        })?;
    let joins = chain::join_inner(draft, &split.ends, doc);
    Ok(SplitJoin {
        survivor: merge.survivor,
        absorbed: merge.absorbed,
        joins,
    })
}
