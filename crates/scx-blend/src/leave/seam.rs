// Written for solidcorex. Apache-2.0.
//! A sharp seam of the rail's own face, read as a boundary (row `PF1930`, pin #2349).
//!
//! A closed wall whose section turns at an angle where it closes (the pin's teardrop prism,
//! one cubic whose two ends meet at a point with different tangents) is one face with one
//! seam edge: both of the edge's fins are on the face, one at each end of its domain. The
//! face does not continue itself across the seam, so a rail reaching it leaves the face
//! there, as a rail on a side face leaves across a side edge onto the face beyond: the round
//! turns at the seam, and the face across is the same face, met from its other end (the
//! pin's closed Turn reads the seam's edge use as the corner's side edge,
//! `SmFilletNx1ClosedCorner::MakeCornerTopology`).
//!
//! A seam whose sides continue each other (a closed surface's smooth seam) is no boundary
//! and is not listed. The seam is read only on a NURBS support that is the face's own
//! surface, where each fin's pcurve is an iso line of the support at an end of its domain
//! ([`super::iso`]): the rail's foot crosses the seam where its own parameter crosses that
//! line's value, a proved one-dimensional root, checked to lie on the edge's span as every
//! crossing is. The sides are told apart by the support's normals on the two fins' lines at
//! the edge's middle, each read from inside the domain: at a sharp seam they differ by more
//! than the rounding of directions ([`crate::chain::ROUNDING`]).

use scx_brep::{Brep, FaceId, UseGeom};
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::{Across, Candidate};
use crate::chain::{ROUNDING, accuracy, curve_of};

/// A sharp seam of the face and the iso lines `(axis, value)` of its two fins.
pub(super) struct Seam<'a> {
    pub(super) candidate: Candidate<'a>,
    pub(super) isos: [(usize, f64); 2],
}

/// The sharp seams of `face` (module docs) other than `own`, on the support `support`;
/// none where the support is not the face's own NURBS surface.
pub(super) fn sharp<'a>(
    body: &'a Brep,
    own: &crate::pieces::EdgePieces,
    face: FaceId,
    support: &Surface,
) -> Vec<Seam<'a>> {
    let mut out: Vec<Seam<'a>> = Vec::new();
    let Surface::Nurbs(net) = support else {
        return out;
    };
    let Some(f) = body.face(face) else {
        return out;
    };
    if !matches!(f.surface(), Surface::Nurbs(s) if s == net) {
        return out;
    }
    let domain = net.domain();
    let (lo, hi) = (domain.min(), domain.max());
    for lp in f.loops() {
        for u in lp.uses() {
            let edge = u.edge();
            let id = edge.id();
            if own.covers(id)
                || out.iter().any(|s| s.candidate.edge == id)
                || edge.fins().any(|fin| fin.face != face)
            {
                continue;
            }
            let Ok((curve, interval)) = curve_of(body, id) else {
                continue;
            };
            let mid = 0.5 * (interval[0] + interval[1]);
            // each fin's iso line at an end of the domain, and the support's normal on it at
            // the edge's middle, read from inside the domain
            let mut sides: Vec<((usize, f64), Vec3)> = Vec::new();
            for l2 in f.loops() {
                for w in l2.uses() {
                    if w.edge().id() != id || w.bound().is_some() {
                        continue;
                    }
                    let UseGeom::Pcurve { curve: pc, .. } = w.geom() else {
                        continue;
                    };
                    let Some((axis, at)) = super::iso::iso_of(pc) else {
                        continue;
                    };
                    let (min, max) = if axis == 0 {
                        (lo.x, hi.x)
                    } else {
                        (lo.y, hi.y)
                    };
                    let inward = if at == min {
                        Approach::Above
                    } else if at == max {
                        Approach::Below
                    } else {
                        continue;
                    };
                    let approach = if axis == 0 {
                        [inward, Approach::Above]
                    } else {
                        [Approach::Above, inward]
                    };
                    if let Some(n) = support.normal(pc.point(mid), approach) {
                        sides.push(((axis, at), n.as_vec()));
                    }
                }
            }
            let [(a, na), (b, nb)] = sides.as_slice() else {
                continue;
            };
            // a seam the face continues itself across is no boundary
            if a == b || !(na.cross(*nb).length() >= ROUNDING) {
                continue;
            }
            out.push(Seam {
                candidate: Candidate {
                    edge: id,
                    onto: face,
                    across: Across::Seam,
                    curve,
                    interval,
                    accuracy: accuracy(body, edge),
                    ends: [
                        (edge.start().id(), edge.start().point()),
                        (edge.end().id(), edge.end().point()),
                    ],
                },
                isos: [*a, *b],
            });
        }
    }
    out
}
