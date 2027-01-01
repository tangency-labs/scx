// Written for solidcorex. Apache-2.0.
//! Faces split on one surface made one in an inward shell's cavity source (row PF3906, the
//! pin's offset as one arrangement merged whole: `offset_executive::merge`, SolidCraft
//! #29686).
//!
//! A bore that breaks out through a wall leaves its cylinder in pieces: a record may split it
//! at the cylinder's own seam angle into a sliver and the rest. Inward, the opening widens by
//! the wall on each side, and a sliver narrower than that is consumed by the faces beside it:
//! the face-by-face offset moves each piece's edges and the sliver's ends pass each other
//! (`ReplaceRefusal::EndsPassed`), a change of topology a replacement does not make. The pin
//! offsets the faces as one arrangement and merges the result, so the consumed piece is gone
//! and the bore is one face in the shell (its outer skin and its cavity).
//!
//! So the cavity's source has each such pair made one before the offset
//! ([`Draft::unsplit`](scx_brep::Draft::unsplit): equal surfaces, the same sides), and the edges
//! left meeting at a vertex nothing else ends at joined there: the point set is the same, only a
//! split nothing needed goes. A pair is merged only where the edge between them
//! is its surface's own parameter seam (one face's extent ends on a seam value, the other's
//! starts on one): the chart's cut, which the pin's face crosses as one; a split of the model
//! (a side split by a cut plane, `PF1686`) stays split in the lining, as in the pin. A pair is
//! merged where the two faces meet across that one edge only, so the merged face never wraps its surface (two halves of a whole
//! cylinder are left as they are: the seam step owns a wrapping face), and where neither is
//! open (an open face is its own rim). Decided up front from the topology and the surfaces'
//! own `==`, before anything is offset; only the cavity's source changes, so the outer skin
//! keeps the body's faces. A pair the draft refuses to merge, or a vertex it refuses to join
//! at, is left split, as the body was; nothing is retried.
//!
//! An edge split where nothing else ends is one edge there too (row PF13947, #4667). A tapered
//! extrusion that closes to ridges splits its ridges and the edges beside them at each height where
//! some other part of it closes. The wall moves the top of such an edge down past a split, and the
//! split, which no face holds, has no place on what is left: the piece above it came out running
//! back over the piece below, or its faces were refused. So each vertex that only two edges end
//! at, both between the same two faces ([`between_two`]), is joined where the two are one curve
//! running on, or lie on one line or one conic, and do not close on each other. An edge of an open
//! face keeps its splits: the rim is compared with the body's own loop, edge for edge. So a split
//! of the body's outside has no counterpart of its own in the hollow.

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, Face, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;

use crate::OffsetError;
use crate::between::read as pay;

/// Whether two faces on one surface meet across its parameter seam: in a periodic direction
/// one face's extent ends on a seam value (`base` plus whole periods) and the other's starts
/// on one, so the edge between them is the chart's cut, not a split of the model; and the two
/// together are shorter than the period, so the merged face does not wrap its surface (two
/// halves of a torus whose second seam edge a notch breaks stay two). Neither may be a whole
/// period across the other direction (a band, not a patch): the pin keeps two bands of a
/// closed net that meet across its other seam as two faces. Within a billionth of the period,
/// the extents' own reading (`Face::uv_extent`).
fn across_seam(f: Face<'_>, g: Face<'_>) -> bool {
    let (Some(a), Some(b)) = (f.uv_extent(), g.uv_extent()) else {
        return false;
    };
    let d = f.surface().domain();
    let on = |dom: ParamDomain, x: Extent1d, y: Extent1d| match dom {
        ParamDomain::Periodic { period, base, .. } => {
            let seam = |t: f64| {
                let k = ((t - base) / period).round();
                (t - (base + k * period)).abs() <= 1e-9 * period
            };
            let short = x.length() + y.length() < period * (1.0 - 1e-9);
            short && ((seam(x.max()) && seam(y.min())) || (seam(y.max()) && seam(x.min())))
        }
        _ => false,
    };
    // A whole period across: a band, not a patch; its pieces stay as they are.
    let band = |dom: ParamDomain, x: Extent1d, y: Extent1d| match dom {
        ParamDomain::Periodic { period, .. } => x.length().max(y.length()) >= period * (1.0 - 1e-9),
        _ => false,
    };
    let (au, bu, av, bv) = (
        a.x_interval(),
        b.x_interval(),
        a.y_interval(),
        b.y_interval(),
    );
    (on(d.u, au, bu) && !band(d.v, av, bv)) || (on(d.v, av, bv) && !band(d.u, au, bu))
}

/// The edges of `body` between two faces on one surface that meet across it alone, neither
/// in `open` (module docs). An edge costs a unit of `look`, and so does each use of a face whose
/// other edges are read.
fn splits(
    body: &Brep,
    open: &BTreeSet<FaceId>,
    look: &mut Budget,
    stop: &Stop,
) -> Result<Vec<EdgeId>, OffsetError> {
    let mut out = Vec::new();
    for e in body.edges() {
        pay(look, 1, stop)?;
        let mut fins = e.fins();
        let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
            continue;
        };
        let (f, g) = (a.face, b.face);
        if f == g || open.contains(&f) || open.contains(&g) {
            continue;
        }
        let (Some(ff), Some(gf)) = (body.face(f), body.face(g)) else {
            continue;
        };
        if ff.surface() != gf.surface() || !across_seam(ff, gf) {
            continue;
        }
        for l in ff.loops() {
            pay(look, l.uses().len(), stop)?;
        }
        let shared = ff
            .uses()
            .map(scx_brep::Use::edge)
            .filter(|x| x.fins().any(|fin| fin.face == g))
            .map(Edge::id)
            .collect::<BTreeSet<_>>();
        if shared.len() == 1 {
            out.push(e.id());
        }
    }
    Ok(out)
}

/// The vertices of `body` that part one edge: two edges end there and no more, each between the
/// same two faces, neither of them in `open` (module docs). A vertex costs a unit of `look`.
// perf: the star of every vertex of an inward shell's body, up to its third edge.
fn between_two(
    body: &Brep,
    open: &BTreeSet<FaceId>,
    look: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<VertexId>, OffsetError> {
    let mut out = BTreeSet::new();
    for v in body.vertices() {
        pay(look, 1, stop)?;
        let mut star = v.edges();
        let (Some(a), Some(b), None) = (star.next(), star.next(), star.next()) else {
            continue;
        };
        let (Some(f), Some(g)) = (sides(a), sides(b)) else {
            continue;
        };
        if f == g && f.iter().all(|x| !open.contains(x)) {
            out.insert(v.id());
        }
    }
    Ok(out)
}

/// The two faces an edge lies between, the lower id first; `None` for a seam, an edge of one face
/// or of three, and a closed edge.
fn sides(e: Edge<'_>) -> Option<[FaceId; 2]> {
    let mut fins = e.fins();
    let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
        return None;
    };
    let [v, w] = e.ends();
    (a.face != b.face && v != w).then(|| [a.face.min(b.face), a.face.max(b.face)])
}

/// `body` with its faces split on one surface made one, and its edges split where nothing else
/// ends (module docs); `None` where there are none to join.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] where `look` runs out, and the stop.
pub(crate) fn unsplit(
    body: &Brep,
    open: &BTreeSet<FaceId>,
    look: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Brep>, OffsetError> {
    let edges = splits(body, open, look, cx.stop)?;
    let parted = between_two(body, open, look, cx.stop)?;
    if edges.is_empty() && parted.is_empty() {
        return Ok(None);
    }
    // the draft's copy, and the finished body's tables
    let slots = body.face_slots() + body.edge_slots() + body.vertex_slots();
    pay(look, slots, cx.stop)?;
    let mut draft = body.edit();
    if !draft.unsplit(&edges, &parted, cx.doc, |n| pay(look, n, cx.stop))? {
        return Ok(None);
    }
    pay(look, slots, cx.stop)?;
    Ok(draft.finish(cx.doc).ok().map(|(made, _)| made))
}
