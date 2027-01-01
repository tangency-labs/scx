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
//! ([`Draft::merge_faces_across`](scx_brep::Draft::merge_faces_across): equal surfaces, the
//! same sides), and the edges left meeting at a vertex nothing else ends at joined there
//! ([`Draft::join_edges_at_anew`](scx_brep::Draft::join_edges_at_anew)): the point set is the
//! same, only a split nothing needed goes. A pair is merged only where the edge between them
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
//! running on, or lie on one line or one conic, and do not close on each other. An edge of an open face keeps its splits: the rim is compared with the body's own
//! loop, edge for edge.

use core::mem::discriminant;
use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::units::Resolution;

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
/// in `open` (module docs).
fn splits(body: &Brep, open: &BTreeSet<FaceId>) -> Vec<EdgeId> {
    let mut out = Vec::new();
    for e in body.edges() {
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
    out
}

/// The vertices of `body` that part one edge: two edges end there and no more, each between the
/// same two faces, neither of them in `open` (module docs). A vertex costs a unit of `look`.
// perf: the star of every vertex of an inward shell's body, up to its third edge.
fn between_two(
    body: &Brep,
    open: &BTreeSet<FaceId>,
    look: &mut Budget,
    stop: &Stop,
) -> Result<Vec<VertexId>, OffsetError> {
    let mut out = Vec::new();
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
            out.push(v.id());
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

/// Whether two pieces that meet in a vertex lie on one line, or on one conic that each has written
/// for itself: the same kind of curve, the middle and both ends of either piece on the other's whole
/// curve to within the resolution. Five points give a conic, and the two share the vertex and the
/// four others. So two halves of a mitre, which are tangent where they meet but lie on two ellipses,
/// stay two. A spline says nothing here.
fn one_carrier(
    pieces: [&EdgeShape; 2],
    res: Resolution,
    look: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let [
        EdgeShape::Curve {
            curve: a,
            interval: i,
        },
        EdgeShape::Curve {
            curve: b,
            interval: j,
        },
    ] = pieces
    else {
        return Ok(false);
    };
    if matches!(a, Curve::Nurbs(_)) || discriminant(a) != discriminant(b) {
        return Ok(false);
    }
    for (whole, piece, run) in [(a, b, j), (b, a, i)] {
        for t in [run.min(), run.mid(), run.max()] {
            pay(look, 1, stop)?;
            // closed forms: nothing to search, and no budget to run out of
            let Ok(met) = whole.invert(piece.point(t), None) else {
                return Ok(false);
            };
            if met.foot().distance > res.zone().mm() {
                return Ok(false);
            }
        }
    }
    Ok(true)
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
    let edges = splits(body, open);
    let parted = between_two(body, open, look, cx.stop)?;
    if edges.is_empty() && parted.is_empty() {
        return Ok(None);
    }
    let mut draft = body.edit();
    let none = BTreeSet::new();
    let parted: BTreeSet<VertexId> = parted.into_iter().collect();
    let mut freed = parted.clone();
    let mut changed = false;
    for e in edges {
        let Some(ends) = draft.edge(e).map(Edge::ends) else {
            continue;
        };
        // A refused merge writes nothing: the pair stays split.
        if draft.merge_faces_across(e, &none, cx.doc).is_ok() {
            changed = true;
            freed.extend(ends);
        }
    }
    for v in freed {
        pay(look, 1, cx.stop)?;
        let Some(vertex) = draft.vertex(v) else {
            continue;
        };
        let star: Vec<_> = (vertex.edges().take(3))
            .filter_map(|e| Some((BTreeSet::from(e.ends()), e.shape()?.clone())))
            .collect();
        let one = match &star[..] {
            [a, b] if parted.contains(&v) => {
                // Two halves of a closed edge stay two: each has the other's ends.
                if a.0 == b.0 {
                    continue;
                }
                one_carrier([&a.1, &b.1], body.resolution(), look, cx.stop)?
            }
            _ => false,
        };
        // A refused join writes nothing: the vertex stays.
        changed |= draft.join_edges_at_anew(v, cx.doc).is_ok()
            || (one && draft.join_curves_at(v, cx.doc).is_ok());
    }
    if !changed {
        return Ok(None);
    }
    Ok(draft.finish(cx.doc).ok().map(|(made, _)| made))
}
