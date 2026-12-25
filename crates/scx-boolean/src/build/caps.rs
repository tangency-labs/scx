// Written for solidcorex. Apache-2.0.
//! A film's caps (PF3843): two faces read as one surface whose outlines part on a third face.
//!
//! Two coaxial cones whose walls stand under the resolution apart square to their generators
//! are one surface to it (`scx_ssi` `coaxial`, PF3843), but a plane square to the axis meets
//! them along two circles their wall's width across apart: `w`, past the resolution, where
//! `w cos a` is under it. The plane's piece between the two circles (a ring, the film's cap)
//! is a coincident piece of the two operands' planes like any other, while the walls either
//! side of the film are an opposite pair (a hollow cone's inner wall against a cone inside
//! it), whose pieces the selection reads as touching. Read so, the walls and the cap part:
//! the common part drops both walls and keeps the cap, a lone ring; a difference keeps the
//! first operand's wall, whose circle is not the one the cap leaves (`Defect(Build)`).
//!
//! Each such pair is read here once, before the selection, from the draft: an opposite
//! coincident pair's two wall pieces, and the same-facing coincident pieces each of whose
//! edges is one of the walls' edges, with an edge of each wall the other wall does not have
//! (the cap spans from one wall's outline to the other's). The selection then reads the
//! walls by their exact side ([`crate::classify::exact_side`]): the film between them is
//! the operands' common material, so a difference keeps the second operand's wall, an
//! exact answer with no film in it. Where the rule keeps the common part only, the film is
//! the result's own material, thinner than the resolution: gone, the walls (as before) and
//! the caps with them, recorded as the walls' film.

use std::collections::BTreeSet;

use scx_brep::{EdgeId, FaceId};

use crate::classify::{Class, Classes};
use crate::faceface::FaceFace;
use crate::geom::Side;
use crate::imprint::Imprint;

/// An opposite coincident pair whose outlines part across a cap ([`capped`]).
#[derive(Debug)]
pub(crate) struct Capped {
    /// Each wall's piece and the operand face it is a piece of, `a`'s then `b`'s.
    pub(crate) walls: [(FaceId, FaceId); 2],
    /// The pieces spanning between the walls' outlines.
    pub(crate) caps: Vec<FaceId>,
}

/// Each opposite coincident pair of `m`'s pieces with a cap between their outlines (see the
/// module). Nothing where the draft has no opposite pair's piece.
///
/// Its work: one pass over the classes; per same-facing coincident piece, its edges against
/// each pair of opposite pieces (a few on any draft that has them).
pub(crate) fn capped(m: &Imprint, cls: &Classes, ff: &FaceFace) -> Vec<Capped> {
    // perf: one pass over the classes per Boolean; the edge sets only for coincident pieces.
    let edges_of = |f: FaceId| -> BTreeSet<EdgeId> {
        m.draft
            .face(f)
            .map_or_default(|x| x.uses().map(|u| u.record().edge).collect())
    };
    let mut walls: [Vec<(FaceId, FaceId, BTreeSet<EdgeId>)>; 2] = [Vec::new(), Vec::new()];
    let mut flat: Vec<FaceId> = Vec::new();
    for (&f, &c) in &cls.class {
        let Some(&(side, of)) = cls.owner.get(&f) else {
            continue;
        };
        match c {
            Class::On { same: false } => {
                let i = usize::from(side == Side::B);
                if let Some(w) = walls.get_mut(i) {
                    w.push((f, of, edges_of(f)));
                }
            }
            Class::On { same: true } => flat.push(f),
            _ => {}
        }
    }
    let [wa, wb] = &walls;
    let mut out: Vec<Capped> = Vec::new();
    for (pa, fa, ea) in wa {
        for (pb, fb, eb) in wb {
            if !ff.coincident.iter().any(|c| c.faces == [*fa, *fb]) {
                continue;
            }
            let caps: Vec<FaceId> = flat
                .iter()
                .copied()
                .filter(|&c| {
                    let e = edges_of(c);
                    let only = |x: &BTreeSet<EdgeId>, y: &BTreeSet<EdgeId>| {
                        e.iter().any(|k| x.contains(k) && !y.contains(k))
                    };
                    !e.is_empty()
                        && e.iter().all(|k| ea.contains(k) || eb.contains(k))
                        && only(ea, eb)
                        && only(eb, ea)
                })
                .collect();
            if !caps.is_empty() {
                out.push(Capped {
                    walls: [(*pa, *fa), (*pb, *fb)],
                    caps,
                });
            }
        }
    }
    out
}

/// A coincident pair of one same-facing piece on each face, read before the selection
/// ([`parted_copies`]).
#[derive(Debug)]
pub(crate) struct Copies {
    /// `a`'s piece, then `b`'s.
    pieces: [FaceId; 2],
    /// `a`'s face, then `b`'s.
    faces: [FaceId; 2],
    /// Whether each piece's outline reaches past the other's: a vertex of it farther than
    /// the zone from every vertex of the other.
    past: [bool; 2],
    /// A bound on the larger piece's area (over its uv box).
    area: f64,
}

/// Each coincident pair whose faces are one same-facing piece each (a cone and a cone one
/// apex taller, PF3843), where one piece's outline reaches past the other's by more than
/// the zone: the two are one surface to the resolution, the selection keeps one copy, and
/// the other's reach past it goes with it. Read before the selection removes either.
///
/// Its work: per coincident pair, the vertices of its two pieces, compared each with each
/// (a few).
pub(crate) fn parted_copies(m: &Imprint, cls: &Classes, ff: &FaceFace, zone: f64) -> Vec<Copies> {
    // perf: per coincident pair of one piece a side, its pieces' vertices each with each.
    let mut out = Vec::new();
    for c in &ff.coincident {
        let one = |side: Side, of: FaceId| -> Option<FaceId> {
            let on: Vec<FaceId> = m
                .pieces
                .get(&(side, of))?
                .iter()
                .copied()
                .filter(|p| cls.class.get(p) == Some(&Class::On { same: true }))
                .collect();
            match on.as_slice() {
                [p] => Some(*p),
                _ => None,
            }
        };
        let (Some(pa), Some(pb)) = (one(Side::A, c.faces[0]), one(Side::B, c.faces[1])) else {
            continue;
        };
        let points = |p: FaceId| -> Vec<scx_num::vector3d::Point3> {
            m.draft.face(p).map_or_default(|f| {
                f.loops()
                    .flat_map(scx_brep::Loop::uses)
                    .filter_map(scx_brep::Use::start)
                    .map(scx_brep::Vertex::point)
                    .collect()
            })
        };
        let (va, vb) = (points(pa), points(pb));
        let reaches = |x: &[scx_num::vector3d::Point3], y: &[scx_num::vector3d::Point3]| {
            x.iter().any(|p| y.iter().all(|q| p.distance(*q) > zone))
        };
        let past = [reaches(&va, &vb), reaches(&vb, &va)];
        if !past.contains(&true) {
            continue;
        }
        let area = [pa, pb]
            .into_iter()
            .map(|p| {
                m.draft
                    .face(p)
                    .and_then(|f| {
                        f.uv_box()
                            .map(|b| crate::removed::area_over(f.surface(), b))
                    })
                    .unwrap_or(f64::INFINITY)
            })
            .fold(0.0_f64, f64::max);
        out.push(Copies {
            pieces: [pa, pb],
            faces: c.faces,
            past,
            area,
        });
    }
    out
}

impl Copies {
    /// `b`'s piece and `a`'s, then `a`'s face, where `b`'s copy stands for the pair: where
    /// `a`'s copy standing would leave out what `b`'s reaches past it or fill what its own
    /// reaches past `b`'s ([`Self::removed`]) and `b`'s copy standing would do neither, so the
    /// result is the exact one whichever operand comes first (PF5236, the 12-17 ruling: a cone
    /// united with one a hair taller, one surface by their radii gap, is the taller cone either
    /// way round; their intersection the lower). Else `None`: `a`'s copy stands, as for any
    /// coincident pair. `solid` as for [`Self::removed`].
    pub(crate) fn b_stands(&self, solid: [bool; 2]) -> Option<(FaceId, FaceId, FaceId)> {
        let [pa, pb] = self.past;
        let [sa, sb] = solid;
        let a_drops = (pb && sb) || (pa && !sa);
        let b_drops = (pa && sa) || (pb && !sb);
        (a_drops && !b_drops).then_some((self.pieces[1], self.pieces[0], self.faces[0]))
    }

    /// `a`'s face, then `b`'s.
    pub(crate) const fn faces(&self) -> [FaceId; 2] {
        self.faces
    }

    /// What the selection's choice of copy removed, with the copy it kept (named): `kept`
    /// says which pieces it kept, `solid` whether a region of one operand's material alone
    /// is solid in the result (`a`'s, then `b`'s). Where it kept one copy and dropped the
    /// other, the dropped copy's reach past the kept one, solid in the exact result, is a
    /// solid left out ([`Removal::Opened`]); the kept copy's reach past the dropped one, void
    /// in it, is a void filled ([`Removal::Closed`]). Nothing where it kept both or neither,
    /// or where the reach is of the kind the result has there anyway.
    pub(crate) fn removed(
        &self,
        kept: impl Fn(FaceId) -> bool,
        solid: [bool; 2],
    ) -> Option<(FaceId, scx_brep::op::Removal, f64)> {
        let [ka, kb] = self.pieces.map(&kept);
        let (k, d) = match (ka, kb) {
            (true, false) => (0, 1),
            (false, true) => (1, 0),
            _ => return None,
        };
        let piece = *self.pieces.get(k)?;
        let how = if *self.past.get(d)? && *solid.get(d)? {
            scx_brep::op::Removal::Opened
        } else if *self.past.get(k)? && !*solid.get(k)? {
            scx_brep::op::Removal::Closed
        } else {
            return None;
        };
        Some((piece, how, self.area))
    }
}
