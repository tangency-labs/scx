// Written for solidcorex. Apache-2.0.
//! An edge a face uses twice is a seam only where its two pcurves lie a whole period apart
//! (row `PF3668`): [`run`] lists each one that is a slit instead as [`Finding::Slit`].
//!
//! **Seam and slit.** A face may use one edge twice, once each way. Where the surface closes
//! on itself (a cylinder's, cone's, sphere's or torus's `u`, a periodic or closed NURBS
//! direction) the two uses are the two sides of the seam: their pcurves name the same points
//! of space from parameters one period apart, and the face lies between them in the
//! parameter plane. Where the two pcurves name the same parameters, the face lies on both
//! sides of the edge in space too: the edge is a cut into the face, a slit, and the face is
//! not the closure of its interior (two regions of it are joined along a line, or a spur
//! runs into it). No valid body holds one. `Draft::finish` accepts it (each use lies on the
//! edge, the two fins disagree about no side), the radial pass reads the pair as a seam
//! (one analytic surface, opposite senses: `opposed` in [`crate::radial`]), and the Euler
//! count of the face's surface is even, so nothing else in the check reports it (row
//! `PF3648`: a shaft's side face fused over itself, held as two bands joined by a slit,
//! passed every test).
//!
//! **Only an edge the face alone uses.** Where a body touches itself along a line (an edge
//! of four fins or more, a cylinder lying on another face along a ruling), a face that runs
//! on across the line uses its edge twice with one pcurve, and the other face's fins part
//! the two: that is a contact, ordered by the radial pass, not a slit. So only an edge every
//! use of which is this face's is asked.
//!
//! **The test.** Both pcurves are the edge's over its interval, so at its middle `s` both
//! lift to one point of the edge. Their uv points there are enclosed
//! ([`Curve2::point_over`] at `s`) and the offset between them taken along each direction.
//! A direction's **wrap** is its period where it is periodic, the width of its domain where
//! the domain has two ends (a closed NURBS net that is not marked periodic meets itself
//! across that width), and unbounded otherwise. The pair is a slit where the offset is
//! certified under half the wrap along both directions: no whole nonzero number of periods
//! lies within the offset's enclosure, so the two uses are one parameter of the surface, not
//! two points it joins. A seam's offset is a period along one direction (the enclosure of a
//! period never reaches half of one), so a seam is never a finding; a pair neither near zero
//! nor near a period is a use off its edge, which the gaps own ([`Finding::PcurveOffEdge`]).
//!
//! The answer reads the edge's own record alone (its two uses' pcurves at one parameter):
//! exact up to the rounding the enclosure carries, no search, no allowance. One unit is
//! charged per pair of uses compared; a face that uses no edge twice is not charged.

use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, UseGeom};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::interval::Ivl;

use crate::error::CheckError;
use crate::findings::Finding;

/// The slits of the body's faces, by face and edge in id order; with `only`, of those faces, in id order.
/// A slit is told by the face, its uses and which faces the edge has: all as they were on a face an edit
/// left alone.
pub(crate) fn run(
    body: &Brep,
    only: Option<&[FaceId]>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Finding>, CheckError> {
    let mut out = Vec::new();
    // perf: a face not asked is not looked at
    let faces: Vec<Face<'_>> = only.map_or_else(
        || body.faces().collect(),
        |only| only.iter().filter_map(|&f| body.face(f)).collect(),
    );
    for face in faces {
        // perf: the edges it uses twice, few or none, before anything is read of an edge
        let mut ids: Vec<EdgeId> = (face.record().loops.iter())
            .flat_map(|l| l.uses.iter().map(|u| u.edge))
            .collect();
        ids.sort_unstable();
        let is_twice = |e: EdgeId| {
            let from = ids.partition_point(|&x| x < e);
            ids.get(from + 1) == Some(&e)
        };
        if ids.windows(2).all(|w| matches!(w, [a, b] if a != b)) {
            continue;
        }
        // Each use with a pcurve of an edge with a curve, by edge.
        let mut uses: Vec<(EdgeId, &Curve2, f64)> = Vec::new();
        for u in face.uses() {
            let e = u.edge();
            if !is_twice(e.id()) {
                continue;
            }
            let (EdgeShape::Curve { interval, .. }, UseGeom::Pcurve { curve, .. }) =
                (e.shape(), u.geom())
            else {
                continue;
            };
            // An edge another face also uses is a line the body touches itself along (four
            // fins or more, the radial pass's), where a face that runs on across it uses it
            // twice with one pcurve by right.
            if e.uses().any(|w| w.face().id() != face.id()) {
                continue;
            }
            uses.push((e.id(), curve, 0.5 * (interval.min() + interval.max())));
        }
        uses.sort_by_key(|&(e, ..)| e);
        if uses.windows(2).all(|w| matches!(w, [a, b] if a.0 != b.0)) {
            continue;
        }
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let d = face.surface().domain();
        let half = [wrap(d.u) * 0.5, wrap(d.v) * 0.5];
        for twice in uses.chunk_by(|a, b| a.0 == b.0).filter(|c| c.len() > 1) {
            let mut found = None;
            'pairs: for (i, &(edge, a, s)) in twice.iter().enumerate() {
                for &(_, b, _) in twice.iter().skip(i + 1) {
                    budget
                        .charge(1)
                        .map_err(|e| CheckError::Exhausted { limit: e.limit })?;
                    let (pa, pb) = (a.point_over(Ivl::from(s)), b.point_over(Ivl::from(s)));
                    let offset = [pb.x - pa.x, pb.y - pa.y];
                    let under = offset
                        .iter()
                        .zip(half)
                        .all(|(o, h)| o.is_finite() && o.mag() < h);
                    if under {
                        found = Some(Finding::Slit {
                            face: face.id(),
                            edge,
                            offset,
                        });
                        break 'pairs;
                    }
                }
            }
            out.extend(found);
        }
    }
    Ok(out)
}

/// The wrap of a direction (module doc): its period, the width of a domain with two ends,
/// infinity otherwise.
fn wrap(d: ParamDomain) -> f64 {
    match d {
        ParamDomain::Periodic { period, .. } => period,
        ParamDomain::Bounded(e) => e.length(),
        _ => f64::INFINITY,
    }
}
