// Written for solidcorex. Apache-2.0.
//! Two sections crossing on the flat end of a previous blend.
//!
//! The old section and the new one bound the step between the
//! two strips. Where they cross twice the step changes sides
//! between the crossings. Its boundary there is a two-edge loop
//! on the same plane facing the other way. Neither strip's
//! surface nor its trim changes, only its section is split.

use super::Insert;
use crate::{InsertError, Rib};
use scx_brep::{
    Brep, Document, Edge, EdgeId, EdgeShape, Face, FaceId, FaceRecord, LoopRecord, Origin, VertexId,
};
use scx_curve::{Curve, CurveError, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::frame::Frame;

use scx_nurbs::Approach;
use scx_surface::{Definition, Plane, Surface};

pub(crate) fn is_strip(surface: &Surface) -> bool {
    matches!(surface, Surface::Procedural(p) if matches!(p.definition(),Definition::Blend(_)))
}

pub(crate) struct Panel {
    face: FaceId,
    old: EdgeId,
    hits: [[f64; 2]; 2],
}

impl Panel {
    /// Only a single cut across a triangular end. Its opposite
    /// edge is untouched and the other two edges are the sides
    /// on which the new section ends.
    pub(crate) fn read(
        face: Face<'_>,
        tip: VertexId,
        old: Edge<'_>,
        rib: &Rib,
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        let Surface::Plane(plane) = face.surface() else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = old.shape() else {
            return Ok(None);
        };
        if face.loops().len() != 1
            || face.uses().take(4).count() != 3
            || old.ends().contains(&tip)
            || !matches!((curve, rib.curve()), (Curve::Nurbs(_), Curve::Nurbs(_)))
        {
            return Ok(None);
        }
        let over = rib.over();
        // The ordinary end test intersects a curve with a surface.
        // Here both trim curves are available on the same plane.
        let mut share = Budget::new(crate::end_fits::WORK.min(budget.remaining()));
        let met = curve.meetings(*interval, rib.curve(), over, reach, &mut share, stop);
        budget.charge(share.used())?;
        let found = match met {
            Ok(x) if x.proved => x,
            Err(CurveError::Stopped) => return Err(InsertError::Stopped),
            _ => return Ok(None),
        };
        let [Meeting::Point { t: a, .. }, Meeting::Point { t: b, .. }] = found.meets[..] else {
            return Ok(None);
        };
        // Opposite transverse crossings away from every end.
        // Leave shared ends, grazes and overlaps to the ordinary trim.
        let ends = [
            old.start().point(),
            old.end().point(),
            rib.curve().point(over.min()),
            rib.curve().point(over.max()),
        ];
        let n = plane.frame().z().as_vec();
        let crossing = |[u, v]: [f64; 2]| {
            let p = curve.point(u);
            let q = rib.curve().point(v);
            let x = curve.jet::<1>(u, Approach::Above).d[0];
            let y = rib.curve().jet::<1>(v, Approach::Above).d[0];
            let det = x.cross(y).dot(n);
            (ends
                .iter()
                .all(|e| e.distance(p) > reach && e.distance(q) > reach)
                && det.abs() > scx_num::fmath::sin(PARALLEL_ANGLE_RAD) * x.length() * y.length())
            .then_some(det)
        };
        if !matches!((crossing(a),crossing(b)),(Some(x),Some(y)) if x*y<0.)
            || curve.point(a[0]).distance(curve.point(b[0])) <= reach
        {
            return Ok(None);
        }
        Ok(Some(Self {
            face: face.id(),
            old: old.id(),
            hits: [a, b],
        }))
    }
}

impl Insert<'_> {
    pub(super) fn split_panel(
        &mut self,
        panel: &Panel,
        doc: Document,
    ) -> Result<FaceId, InsertError> {
        let Panel {
            face,
            old,
            hits: [a, b],
        } = *panel;
        let bad = || InsertError::Loop { face };
        let f = self.draft.face(face).ok_or_else(bad)?;
        let Surface::Plane(p) = f.surface() else {
            return Err(bad());
        };
        let fr = *p.frame();
        let sides = f.record().sides;
        let [lp] = f.record().loops.as_slice() else {
            return Err(bad());
        };
        let k = lp.uses.iter().position(|u| u.edge == old).ok_or_else(bad)?;
        if lp.uses.len() != 4 {
            return Err(bad());
        }
        let new = lp.uses.get((k + 2) % 4).ok_or_else(bad)?.edge;
        let mut split = |edge: EdgeId, u: f64, v: f64| -> Result<[VertexId; 2], InsertError> {
            let (x, rest) = self.draft.split_edge(edge, u.min(v)).map_err(|_| bad())?;
            let (y, _) = self.draft.split_edge(rest, u.max(v)).map_err(|_| bad())?;
            Ok(if u < v { [x, y] } else { [y, x] })
        };
        let keep = split(old, a[0], b[0])?;
        let drop = split(new, a[1], b[1])?;
        for (i, j) in keep.into_iter().zip(drop) {
            let at = |v| self.draft.vertex(v).map(scx_brep::Vertex::point);
            if at(i).ok_or_else(bad)?.distance(at(j).ok_or_else(bad)?) > self.tol {
                return Err(bad());
            }
            self.merge_vertex(j, i)?;
        }
        // Walk from the start of the old section. The loop now
        // reads A0 A1 A2 side B0 B1 B2 side. A1 and B1 form the
        // turned patch. Each remaining piece closes on a side.
        let f = self.draft.face(face).ok_or_else(bad)?;
        let mut uses = f.record().loops.first().ok_or_else(bad)?.uses.clone();
        // Splitting preserves the order of the uses around the
        // face, even if a curve runs against its use. Rotate the
        // eight pieces to start at the old section.
        let pos = uses.iter().position(|u| u.edge == old).ok_or_else(bad)?;
        let forward = uses
            .get(pos)
            .is_some_and(|u| u.sense == scx_num::frame::Sense::Forward);
        if uses.len() != 8 {
            return Err(bad());
        }
        uses.rotate_left(if forward { pos } else { (pos + 6) % 8 });
        let Ok([a0, a1, a2, side, b0, b1, b2, other]) = <[_; 8]>::try_from(uses) else {
            return Err(bad());
        };
        let part = |edges| vec![LoopRecord::new(edges)];
        let same = f.surface().clone();
        let turned = Frame::new(fr.origin(), -fr.z().as_vec(), fr.x().as_vec()).ok_or_else(bad)?;
        self.draft
            .edit_face(face, |r| r.loops = part(vec![a2, side, b0]))
            .ok_or_else(bad)?;
        let mut add = |s, loops| -> Result<FaceId, InsertError> {
            let child = self.draft.add_face(FaceRecord::new(s, sides, loops))?;
            self.draft.derive(child, Origin::Face(face))?;
            self.draft.write_pcurves(child, &doc).map_err(|_| bad())?;
            Ok(child)
        };
        add(same, part(vec![b2, other, a0]))?;
        add(Surface::Plane(Plane::new(turned)), part(vec![a1, b1]))
    }
}

/// Resolve neighbours from each turned patch *after* the shared nets
/// have been joined. Two strips at insertion may now be one face.
/// Check that the strips do not cross elsewhere, once per pair.
pub(super) fn check(
    out: &Brep,
    middles: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    if middles.is_empty() {
        return Ok(());
    }
    let mut pairs = Vec::with_capacity(middles.len());
    for &face in middles {
        let bad = || InsertError::Loop { face };
        let patch = out.face(face).ok_or_else(bad)?;
        let mut sides = patch.uses().map(|u| {
            let e = u.edge();
            let other = e.fins().find(|fin| fin.face != face)?.face;
            (e.fins().len() == 2 && out.face(other).is_some_and(|f| is_strip(f.surface())))
                .then_some(other)
        });
        let (Some(Some(a)), Some(Some(b)), None) = (sides.next(), sides.next(), sides.next())
        else {
            return Err(bad());
        };
        if a == b {
            return Err(bad());
        }
        pairs.push((a.min(b), a.max(b)));
    }
    pairs.sort_unstable();
    pairs.dedup();
    let (bad, open) =
        scx_check::faces_cross_pairs(out, &pairs, budget, stop).map_err(crate::room::lift)?;
    if (!bad.is_empty() || !open.is_empty())
        && let Some(&face) = middles.first()
    {
        return Err(InsertError::Loop { face });
    }
    Ok(())
}
