// Written for solidcorex. Apache-2.0.
//! The mate on a NURBS or procedural face (the pin's `MateLaminaEdgeToSurface`, `brep::p2`,
//! on a face whose surface is no analytic kind), row `PF1896`: a NURBS face, and a blend, an
//! offset, a revolution or an extrusion face read on its exact net or form as `Grow::nurbs`
//! reads it (ledger-surface-5 slice 2, [`scx_surface::extend_sides_over`]).
//!
//! The pin's route, for one face that is its NURBS surface's whole box, the picked edge all of
//! one side of it and its two neighbours along the sides beside it:
//!
//! - the edge's distance from the mating surface is read at the pin's 21 points along it;
//!   at most the tolerance, nothing moves;
//! - the face's surface is extended past every side by 1.5 times that distance, ruled (the
//!   pin's `extended_sides(ALL, Ruled, ..)`, [`scx_surface::extend_sides_over`]): the extension
//!   keeps the face's net bit for bit, so the face is where it was on it;
//! - the extended surface is intersected with the mating surface; the new edge is a section
//!   piece both neighbours meet, each neighbour run on (or cut back) along its iso line of the
//!   extended surface, which is the neighbour itself over the old box, to where it crosses the
//!   piece (the pin extends the neighbours' uv lines, which on a whole box are these isos);
//! - the face takes the extended surface.
//!
//! Against the pin: the pin takes the first section curve, in its intersector's order, that
//! both extended neighbours hit; here the pieces are tried nearest the edge's middle first, an
//! order that does not depend on the intersector's. The pin trims the extended surface to the
//! new trims' uv box joined with the old box, or keeps the old surface where the new trims fit
//! it; here the face takes the whole extension (the face itself is the same).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::Owing;
use scx_brep::{EdgeId, EdgeShape, Entity, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::cert::Basis;
use scx_nurbs_surface::{Boundary, ParamAxis};
use scx_surface::{ContinueAs, Surface, SurfaceError};

use super::{
    ExtendRefusal, ExtendUnsupported, Grow, Keep, NEAR, Plan, Runs, box_corner, grow_error,
    net_view, on_curve, pcurve_box, use_sides,
};
use crate::error::LocalError;
use crate::replace::{NewCurve, absent};

/// The pin's samples along the edge for its distance from the mating surface: the points at
/// `j / 20` of its interval, `j` in `0..=20`.
const DISTANCE_STEPS: u32 = 20;

/// The pin's `surface_extension_factor` (upstream's default): the face's surface is extended
/// by this many times the edge's distance from the mating surface.
const SURFACE_EXTENSION: f64 = 1.5;

impl Grow<'_, '_> {
    /// Edge `e` of the one NURBS face `face` moved onto `mating` (module docs).
    pub(super) fn mated_net(
        &mut self,
        e: EdgeId,
        face: FaceId,
        mating: &Surface,
    ) -> Result<Plan, LocalError> {
        let body = self.work.body;
        let f = body.face(face).ok_or_else(|| absent(face.into()))?;
        if body.faces().len() != 1 || f.loops().count() != 1 {
            return Err(ExtendUnsupported::Surface(face).into());
        }
        // A NURBS face's box is its net's; a procedural one's the box its straight pcurves
        // span, checked below to be its whole box.
        let dom = match f.surface() {
            Surface::Nurbs(n) => n.domain(),
            Surface::Procedural(_) => pcurve_box(f).ok_or(ExtendUnsupported::Surface(face))?,
            _ => return Err(ExtendUnsupported::Surface(face).into()),
        };
        let n = net_view(f.surface(), dom).ok_or(ExtendUnsupported::Surface(face))?;
        let band = NEAR * self.work.tol;
        // The face is its surface's whole box, the edge all of one side of it.
        let on = use_sides(f, &n, dom, band).ok_or(ExtendUnsupported::NotSide(e))?;
        let mut along = on.iter().filter(|&&(h, _)| h == e).map(|&(_, s)| s);
        let (Some(side), None) = (along.next(), along.next()) else {
            return Err(ExtendUnsupported::NotSide(e).into());
        };
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Err(ExtendUnsupported::Curve(e).into());
        };
        let [v0, v1] = edge.ends();
        if v0 == v1 {
            return Err(ExtendUnsupported::Vertex(v0).into());
        }
        // The edge's distance from the mating surface, at the pin's points.
        let mut far = 0.0_f64;
        for j in 0..=DISTANCE_STEPS {
            let p = curve.point(interval.evaluate(f64::from(j) / f64::from(DISTANCE_STEPS)));
            let (_, dist) = self.work.foot(mating, p)?;
            far = far.max(dist);
        }
        if far <= self.work.tol {
            return Ok(Plan {
                vertices: BTreeMap::new(),
                added: Vec::new(),
                edges: BTreeMap::new(),
                faces: BTreeSet::new(),
                surfaces: BTreeMap::new(),
                fitted: BTreeSet::new(),
            });
        }
        self.d = far;
        self.corners = self.corners()?;
        let grown = scx_surface::extend_sides_over(
            f.surface(),
            dom,
            ContinueAs::Ruled,
            SURFACE_EXTENSION * far,
            self.work.budget,
            self.work.stop,
        )
        .map_err(|err| grow_error(err, face, e))?;
        for owed in grown.owed {
            self.owed.push(Owing {
                owed,
                at: Some(Entity::Face(face)),
                basis: Basis::Sampled { owed },
            });
        }
        // A procedural result's isos are its net's: a blend's exactly, an offset's within its
        // certified bound.
        let g = net_view(&grown.surface, grown.to).ok_or(ExtendUnsupported::Surface(face))?;
        // Each end: its neighbour along a side beside, and that side's iso on the extension.
        let beside = match side {
            Boundary::UMin | Boundary::UMax => [Boundary::VMin, Boundary::VMax],
            Boundary::VMin | Boundary::VMax => [Boundary::UMin, Boundary::UMax],
        };
        let mut ends: Vec<(VertexId, EdgeId, Curve)> = Vec::with_capacity(2);
        for v in [v0, v1] {
            let p = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
            let at = [0, 1]
                .into_iter()
                .find(|&i| f.surface().point(box_corner(dom, side, i)).distance(p) <= band)
                .ok_or(ExtendUnsupported::NotSide(e))?;
            let uv = box_corner(dom, side, at);
            let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
            let mut others = vx.edges().map(scx_brep::Edge::id).filter(|&h| h != e);
            let (Some(nb), None) = (others.next(), others.next()) else {
                return Err(ExtendUnsupported::Vertex(v).into());
            };
            if body.edge(nb).ok_or_else(|| absent(nb.into()))?.fins().len() != 1 {
                return Err(ExtendUnsupported::Vertex(v).into());
            }
            if !on.iter().any(|&(h, s)| h == nb && beside.contains(&s)) {
                return Err(ExtendUnsupported::NotSide(nb).into());
            }
            let iso = match side {
                Boundary::UMin | Boundary::UMax => g.iso(ParamAxis::V, uv.y),
                Boundary::VMin | Boundary::VMax => g.iso(ParamAxis::U, uv.x),
            }
            .map_err(SurfaceError::Nurbs)?;
            ends.push((v, nb, Curve::Nurbs(Arc::new(iso))));
        }
        // perf: SD167. The parabola sheet's top onto `z = 1.5` costs 3.5x the pin's op (scx 83.9M
        // instructions, pin 23.6M): the traced section and the fitted pcurves of the new edge;
        // its side onto `y = 1.3` 1.2x (11.3M, 9.4M); the quarter torus's side turned round its
        // axis (ledger-surface-7) 3.2x (197.8M, 61.4M). Recorded for the speed work.
        // The section's pieces, nearest the edge's middle first.
        let mid = curve.point(interval.mid());
        let corners = self.corners;
        // A blend is its exact net: the section is made on it. An offset's net is only within
        // its bound, so an offset is sectioned as itself (not yet in general: refused typed).
        let exact = grown.surface.exact();
        let pieces = match self.work.section_of(e, &exact, mating, &corners)? {
            NewCurve::Pieces(pieces, _) => pieces,
            NewCurve::Coincident => return Err(ExtendRefusal::OnMating(e).into()),
            NewCurve::Seam(_) | NewCurve::Carried(..) | NewCurve::Given(_) | NewCurve::Kept(_) => {
                Vec::new()
            }
        };
        let mut ordered: Vec<(f64, Curve)> = Vec::with_capacity(pieces.len());
        for piece in pieces {
            let inv = piece.curve.invert_within(
                mid,
                Some(&piece.span),
                self.work.budget,
                self.work.stop,
            )?;
            let dist = piece.curve.foot_within(&piece.span, mid, inv).distance;
            ordered.push((dist, piece.curve));
        }
        ordered.sort_by(|a, b| a.0.total_cmp(&b.0));
        // The first piece both neighbours meet (the pin's `uv_curve_hit` on each).
        'pieces: for (_, piece) in ordered {
            let on = Keep::On(piece.clone());
            let mut vertices = BTreeMap::new();
            for (v, nb, iso) in &ends {
                let old = body.vertex(*v).ok_or_else(|| absent((*v).into()))?.point();
                // A corner already on the piece stays.
                let (_, dist) = self.work.foot(mating, old)?;
                if dist <= self.work.tol
                    && on_curve(&piece, old, self.work.tol, self.work.budget, self.work.stop)?
                {
                    vertices.insert(*v, old);
                    continue;
                }
                let (_, out) = self.carried(*nb, *v)?;
                let to = self.far(*nb, *v)?;
                match self.reach(iso, old, out, mating, Some(&on), to)? {
                    Some(p) => {
                        vertices.insert(*v, p);
                    }
                    None => continue 'pieces,
                }
            }
            let place = |v: VertexId| -> Result<_, LocalError> {
                match vertices.get(&v) {
                    Some(p) => Ok(*p),
                    None => Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point()),
                }
            };
            let mut edges = BTreeMap::new();
            let span = self.span(e, Some(&piece), Runs::Alike, place(v0)?, place(v1)?, false)?;
            edges.insert(e, span);
            for (_, nb, iso) in &ends {
                let [a, b] = body.edge(*nb).ok_or_else(|| absent((*nb).into()))?.ends();
                let span = self.span(*nb, Some(iso), Runs::Alike, place(a)?, place(b)?, false)?;
                edges.insert(*nb, span);
            }
            return Ok(Plan {
                vertices,
                added: Vec::new(),
                edges,
                faces: BTreeSet::from([face]),
                surfaces: BTreeMap::from([(face, grown.surface.clone())]),
                fitted: BTreeSet::from([face]),
            });
        }
        Err(ExtendRefusal::NoSection(e).into())
    }
}
