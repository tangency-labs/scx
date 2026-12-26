// Written for solidcorex. Apache-2.0.
//! An operand's corner wedge thinner than the resolution, lying on a face of the other
//! operand, is gone before the selection (`PF4210`; Brett's 12-12 sub-resolution ruling:
//! thinner than the resolution is gone, with a warning, never refused).
//!
//! A triangle prism whose base corner, 0.0037 rad sharp, stands on another prism's base,
//! where a vertex of that prism stands on the base 2.7e-5..2.7e-3 from the corner and under
//! the triangle's slanted side by less than the resolution: the imprint merges that vertex
//! with the side, so the triangle's corner from its tip to the vertex is a wedge whose two
//! walls (a piece of the side, `s`, and a piece of the base, `p`) are bounded by the same
//! edges except at the triangle's end faces, where the side's and the base's edges are two
//! straight edges between one pair of vertices, each pair bounding a lens of the end face
//! ([`lens_of`]). Both walls lie on the other prism's base within the coincidence, one with
//! its normal and one against it. Read as they are, the selection keeps an odd number of
//! them for every operation but the union (the intersection the base's, the difference the
//! side's, the difference the other way round neither), and the edges between them are left
//! with one face (`Defect(Build)`).
//!
//! The wedge is read as gone from its operand, which is then the operand cut at the vertex:
//! its walls and its end faces' lenses leave the draft, and the other operand's pieces in
//! their place (those bounded by the same edges, the lens twins read as one edge) are
//! classed out of it, in the void beside its face `p`. Each operation then builds its own
//! answer from the operand without the wedge: the union and the difference the triangle's
//! way are unchanged (the wedge lies in the other prism), the intersection loses it, and the
//! difference the other way round keeps the other prism's base where the wedge stood. The
//! wedge is warned ([`WarningKind::FeatureRemoved`], [`Removal::Collapsed`], as
//! [`super::drop_lenses`] warns a lens) and recorded once: it lies between its two walls,
//! so its volume is at most the wall `p`'s area (over its uv box,
//! [`crate::removed::area_over`]) times the most a vertex of either wall stands off the
//! other's plane (the distance between two planes is linear over a polygon, so the widest
//! is at a vertex; the cap's area times the lens's width, read at the end faces only, would
//! understate it). The pairs of operand faces the wedge lies between are recorded with it:
//! the guard's reading of a solid lost between them, or a strip's lump there, is this
//! wedge, not a second removal.
//!
//! Only planar walls are read.
// perf: with no lens and no folded spur in the draft, one look at each piece's loops. With
// one, each planar piece's edge set is read once (a map insert per piece), and each wedge
// found scans the pieces once more for the other side's pieces in its place.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Removal, Removed, Warning, WarningKind};
use scx_brep::{EdgeId, EdgeShape, Entity, FaceId, FaceSide, VertexId};
use scx_curve::Curve;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::classify::{Class, Classes};
use crate::geom::{Operands, Side};
use crate::imprint::Imprint;

/// A face of the draft that is a lens of two straight edges between one pair of vertices,
/// the edges standing within the zone of each other at both vertices: its two edges, its
/// length (between the vertices) and its width (the most both lines stand off a vertex).
pub(super) fn lens_of(m: &Imprint, f: FaceId, zone: f64) -> Option<([EdgeId; 2], f64, f64)> {
    let line = |e: EdgeId| match m.draft.edge(e).map(|v| (v.ends(), v.shape())) {
        Some((
            ends,
            Some(EdgeShape::Curve {
                curve: Curve::Line(l),
                ..
            }),
        )) => Some((ends, *l)),
        _ => None,
    };
    let face = m.draft.face(f)?;
    let [l] = face.record().loops.as_slice() else {
        return None;
    };
    let [a, b] = l.uses.as_slice() else {
        return None;
    };
    if a.edge == b.edge || a.sense != b.sense.reversed() {
        return None;
    }
    let ((ea, la), (eb, lb)) = (line(a.edge)?, line(b.edge)?);
    if ea != eb {
        return None;
    }
    let at = ea.map(|v| m.draft.vertex(v).map(scx_brep::Vertex::point));
    let [Some(p), Some(q)] = at else {
        return None;
    };
    let off = |x: Point3, l: &scx_curve::Line| {
        let d = l.direction().normalized()?.as_vec();
        let v = x - l.origin();
        Some((v - d * v.dot(d)).length())
    };
    let width = [p, q]
        .into_iter()
        .map(|x| Some(off(x, &la)? + off(x, &lb)?))
        .try_fold(0.0_f64, |w, x| Some(w.max(x?)))?;
    (width < zone).then_some(([a.edge, b.edge], p.distance(q), width))
}

/// The wedges [`find`] read: the pieces that leave the draft, the other side's pieces in
/// their place with their class, and what is warned and recorded.
#[derive(Default)]
pub(super) struct Wedges {
    /// The wedges' walls and lenses.
    pub(super) gone: BTreeSet<FaceId>,
    /// The other operand's pieces in a wedge's place, out of the wedge's operand.
    pub(super) out: BTreeMap<FaceId, Class>,
    /// One warning per lens of a wedge (its wall where it has none).
    pub(super) warnings: Vec<Warning>,
    /// One record per wedge.
    pub(super) removed: Vec<Removed>,
    /// The ends of the draft edges of the wedges' walls: a corner the imprint folded into a
    /// spur there ([`Imprint::spurs`]) is the wedge's end, recorded with the wedge.
    pub(super) ends: BTreeSet<[VertexId; 2]>,
    /// Each pair of operand faces (`a`'s, `b`'s) a wedge lies between, its walls' and the
    /// other operand's faces in its place, with its walls: the wedge's record holds what the
    /// pair's other readings (a lost pair, a strip's lump) would record of it.
    pub(super) pairs: Vec<([FaceId; 2], Vec<FaceId>)>,
}

/// Every wedge under the resolution in `m`'s draft (module docs), `cls` its classes.
pub(super) fn find(ops: Operands<'_>, m: &Imprint, cls: &Classes, zone: f64) -> Wedges {
    let mut out = Wedges::default();
    // Each lens: its face, side and edges.
    let lenses: Vec<(FaceId, Side, [EdgeId; 2])> = cls
        .owner
        .iter()
        .filter_map(|(&f, &(side, _))| Some((f, side, lens_of(m, f, zone)?.0)))
        .collect();
    // A wedge's walls have lenses at its ends, or the imprint folded its corner into a spur
    // ([`Imprint::spurs`]): with neither, there is none.
    if lenses.is_empty() && m.spurs.is_empty() {
        return out;
    }
    // A lens's two edges read as one, the lower id.
    let twin: BTreeMap<EdgeId, EdgeId> = lenses
        .iter()
        .flat_map(|&(_, _, [a, b])| [(a, a.min(b)), (b, a.min(b))])
        .collect();
    let raw = |f: FaceId| -> BTreeSet<EdgeId> {
        m.draft.face(f).map_or_else(BTreeSet::new, |fc| {
            fc.uses().map(|u| u.record().edge).collect()
        })
    };
    let edges = |f: FaceId| -> BTreeSet<EdgeId> {
        raw(f)
            .into_iter()
            .map(|e| twin.get(&e).copied().unwrap_or(e))
            .collect()
    };
    // Each side's planar pieces by their edges, a lens's two read as one.
    let mut by_edges: BTreeMap<(Side, BTreeSet<EdgeId>), Vec<FaceId>> = BTreeMap::new();
    for (&f, &(side, _)) in &cls.owner {
        if m.draft
            .face(f)
            .is_some_and(|fc| matches!(fc.surface(), Surface::Plane(_)))
        {
            by_edges.entry((side, edges(f))).or_default().push(f);
        }
    }
    for ((side, ep), faces) in &by_edges {
        let side = *side;
        let [p, s] = faces[..] else {
            continue;
        };
        let Some(width) = apart(m, p, s).filter(|&w| w < zone) else {
            continue;
        };
        // The void beside the wall `p`'s operand face.
        let Some(&(_, of)) = cls.owner.get(&p) else {
            continue;
        };
        let Some(face) = ops.of(side).face(of) else {
            continue;
        };
        let Some(void) = [FaceSide::Front, FaceSide::Back]
            .into_iter()
            .map(|x| face.shell(x).region())
            .find(|r| !r.is_solid())
        else {
            continue;
        };
        // The lenses at the wedge's ends: those of its side with one edge in each wall.
        let (rp, rs) = (raw(p), raw(s));
        let ends: Vec<FaceId> = lenses
            .iter()
            .filter(|&&(_, ls, [a, b])| {
                ls == side
                    && ((rp.contains(&a) && rs.contains(&b))
                        || (rp.contains(&b) && rs.contains(&a)))
            })
            .map(|l| l.0)
            .collect();
        let mut places = vec![ep.clone()];
        places.extend(ends.iter().map(|&l| edges(l)));
        let mine: BTreeSet<FaceId> = [p, s]
            .iter()
            .filter_map(|w| Some(cls.owner.get(w)?.1))
            .collect();
        let mut theirs: BTreeSet<FaceId> = BTreeSet::new();
        for (&g, &(gs, of)) in &cls.owner {
            if gs != side && places.contains(&edges(g)) {
                out.out.insert(g, Class::Out(void.id()));
                theirs.insert(of);
            }
        }
        for &x in &mine {
            for &y in &theirs {
                let pair = if side == Side::A { [x, y] } else { [y, x] };
                out.pairs.push((pair, vec![p, s]));
            }
        }
        out.gone.extend([p, s]);
        out.gone.extend(ends.iter().copied());
        out.ends
            .extend(rp.iter().filter_map(|&e| Some(m.draft.edge(e)?.ends())));
        let named = if ends.is_empty() { vec![p] } else { ends };
        out.warnings.extend(named.into_iter().map(|f| Warning {
            entity: Entity::Face(f),
            kind: WarningKind::FeatureRemoved {
                how: Removal::Collapsed,
            },
        }));
        let area = m.draft.face(p).map_or(f64::INFINITY, |fc| {
            fc.uv_box().map_or(f64::INFINITY, |b| {
                crate::removed::area_over(fc.surface(), b)
            })
        });
        out.removed.push(Removed {
            how: Removal::Collapsed,
            area,
            bound: area * width,
            owed: None,
        });
    }
    out
}

/// The most a vertex of either of the planar pieces `p` and `s` stands off the other's
/// plane: the distance between two planes is linear over a polygon, so the widest the two
/// stand apart over pieces with the same vertices. `None` where either is no plane.
fn apart(m: &Imprint, p: FaceId, s: FaceId) -> Option<f64> {
    let plane = |f: FaceId| match m.draft.face(f)?.surface() {
        Surface::Plane(q) => Some(*q.frame()),
        _ => None,
    };
    let (fp, fs) = (plane(p)?, plane(s)?);
    let mut width: f64 = 0.0;
    for (f, other) in [(p, fs), (s, fp)] {
        for u in m.draft.face(f)?.uses() {
            let x = u.start()?.point();
            width = width.max((x - other.origin()).dot(other.z().as_vec()).abs());
        }
    }
    Some(width)
}
