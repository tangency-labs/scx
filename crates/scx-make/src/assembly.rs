// Written for solidcorex. Apache-2.0.
//! The writer every constructor goes through: one draft with the outside and a solid
//! region decided at construction, vertices, edges made once and shared, and faces whose
//! loops get their exact pcurves from `Draft::exact_loops`.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::{
    Absent, Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, Fin, Given,
    LoopRecord, RegionId, ShellId, ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Curve2, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Claim, Method, Proofs, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::{Defect, MakeError};

/// A body being written: one solid, or more by `begin_solid`, or a sheet.
pub(crate) struct Assembly<'d> {
    draft: Draft,
    doc: &'d Document,
    /// The shell of the outside region that faces are being added to: the front of every
    /// solid face. A sheet has none.
    outside: Option<ShellId>,
    /// The shell of the solid region faces are being added to: the back of every face. A
    /// sheet has none.
    solid: Option<ShellId>,
    /// The solid region faces are being added to. A sheet has none.
    region: Option<RegionId>,
    /// The straight edges made so far, by their ends in id order, each with the vertex its
    /// curve starts at.
    lines: BTreeMap<(VertexId, VertexId), (EdgeId, VertexId)>,
}

impl<'d> Assembly<'d> {
    /// An empty draft with the outside's shell and a solid region's.
    pub(crate) fn new(doc: &'d Document) -> Result<Self, MakeError> {
        Self::on(Draft::new(), doc)
    }

    /// The caller records lineage on the draft before finishing it.
    pub(crate) fn into_draft(self) -> Draft {
        self.draft
    }

    pub(crate) fn on(mut draft: Draft, doc: &'d Document) -> Result<Self, MakeError> {
        let outside = draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
        let region = draft.add_region(true)?;
        let solid = draft.add_shell(ShellRecord::new(region))?;
        Ok(Self {
            draft,
            doc,
            outside: Some(outside),
            solid: Some(solid),
            region: Some(region),
            lines: BTreeMap::new(),
        })
    }

    /// An empty draft for sheets: no solid region, and a shell of its own for each face.
    pub(crate) fn sheets(doc: &'d Document) -> Self {
        Self {
            draft: Draft::new(),
            doc,
            outside: None,
            solid: None,
            region: None,
            lines: BTreeMap::new(),
        }
    }

    /// Starts another solid: a solid region with a shell of its own, and a shell of its own
    /// in the outside region (a shell must be connected, and two solids apart are not). The
    /// faces added from now on have them at their front and back.
    pub(crate) fn begin_solid(&mut self) -> Result<(), MakeError> {
        self.outside = Some(self.draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?);
        let region = self.draft.add_region(true)?;
        self.solid = Some(self.draft.add_shell(ShellRecord::new(region))?);
        self.region = Some(region);
        Ok(())
    }

    /// The shells in front of and behind the solid faces being added.
    pub(crate) fn sides(&self) -> Result<[ShellId; 2], MakeError> {
        match (self.outside, self.solid) {
            (Some(outside), Some(solid)) => Ok([outside, solid]),
            _ => Err(MakeError::Defect(Defect::NoSolid)),
        }
    }

    /// The shells either side of a new hollow in the solid being written: a void region's
    /// shell in front and a new shell of the solid behind (a shell must be connected, and
    /// the hollow's lining is apart from the solid's outer shell).
    pub(crate) fn hollow(&mut self) -> Result<[ShellId; 2], MakeError> {
        let region = self.region.ok_or(MakeError::Defect(Defect::NoSolid))?;
        let void = self.draft.add_region(false)?;
        let front = self.draft.add_shell(ShellRecord::new(void))?;
        let back = self.draft.add_shell(ShellRecord::new(region))?;
        Ok([front, back])
    }

    /// A new shell in the outside region for a sheet's connected piece: both sides of each
    /// of its faces.
    /// A sheet assembly whose every face (by [`Self::face`]) goes in one shell with the
    /// outside on both sides: one connected sheet.
    pub(crate) fn one_sheet(doc: &'d Document) -> Result<Self, MakeError> {
        let mut asm = Self::sheets(doc);
        let shell = asm.draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
        asm.outside = Some(shell);
        asm.solid = Some(shell);
        Ok(asm)
    }

    pub(crate) fn sheet_shell(&mut self) -> Result<[ShellId; 2], MakeError> {
        let shell = self.draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
        Ok([shell, shell])
    }

    pub(crate) fn vertex(&mut self, p: Point3) -> Result<VertexId, MakeError> {
        Ok(self.draft.add_vertex(VertexRecord::new(p))?)
    }

    /// A vertex at `p` whose accuracy is `acc` mm when given, beyond the resolution (a
    /// sweep's profile vertex turning in place about an arc piece's axis).
    pub(crate) fn vertex_within(
        &mut self,
        p: Point3,
        acc: Option<f64>,
    ) -> Result<VertexId, MakeError> {
        let mut record = VertexRecord::new(p);
        record.accuracy = acc
            .and_then(|mm| Accuracy::new(Length::from_mm(mm)))
            .map(|acc| {
                Arc::new(Recorded {
                    acc,
                    basis: Basis::Measured,
                })
            });
        Ok(self.draft.add_vertex(record)?)
    }

    /// Records that the body leaves `r` out ([`Draft::note_removed`]).
    pub(crate) fn note_removed(&mut self, r: scx_brep::op::Removed) {
        self.draft.note_removed(r);
    }

    /// An edge along `curve` over `interval` from `ends[0]` to `ends[1]`, not shared.
    pub(crate) fn edge(
        &mut self,
        curve: Curve,
        interval: Extent1d,
        ends: [VertexId; 2],
    ) -> Result<EdgeId, MakeError> {
        Ok(self
            .draft
            .add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))?)
    }

    /// [`Self::edge`] recording `accuracy` (a copy of another body's edge, its accuracy and
    /// all).
    pub(crate) fn edge_within(
        &mut self,
        curve: Curve,
        interval: Extent1d,
        ends: [VertexId; 2],
        accuracy: Option<Recorded>,
    ) -> Result<EdgeId, MakeError> {
        let mut geom = EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends);
        geom.accuracy = accuracy.map(Arc::new);
        Ok(self.draft.add_edge(geom)?)
    }

    /// The collapsed edge at `v`: a pole's or an apex's, used once by the face round it.
    pub(crate) fn collapsed(&mut self, v: VertexId) -> Result<EdgeId, MakeError> {
        Ok(self
            .draft
            .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))?)
    }

    /// The closed edge round the circle of `radius` about `frame`'s z axis, counter-clockwise
    /// about it over one turn from its one vertex, which is made at `frame`'s x axis.
    pub(crate) fn circle(
        &mut self,
        frame: Frame,
        radius: f64,
    ) -> Result<(EdgeId, VertexId), MakeError> {
        let v = self.vertex(frame.origin() + *frame.x() * radius)?;
        Ok((self.circle_on(frame, radius, v)?, v))
    }

    /// The closed edge round the circle of `radius` about `frame`'s z axis, counter-clockwise
    /// about it over one turn from `v`, a vertex made at `frame`'s x axis: [`Self::circle`]
    /// for a vertex made before (so that another edge through it can be made first).
    pub(crate) fn circle_on(
        &mut self,
        frame: Frame,
        radius: f64,
        v: VertexId,
    ) -> Result<EdgeId, MakeError> {
        let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward)?;
        let turn = Extent1d::new(0.0, core::f64::consts::TAU)
            .ok_or(MakeError::Defect(Defect::Interval))?;
        self.edge(Curve::Circle(circle), turn, [v, v])
    }

    /// The straight edge between `a` and `b`, made the first time, with the sense of a use
    /// that runs from `a` to `b`. Its curve runs from the lower id to the higher over
    /// `[0, 1]`.
    pub(crate) fn line(&mut self, a: VertexId, b: VertexId) -> Result<(EdgeId, Sense), MakeError> {
        let first = if a < b { a } else { b };
        self.line_from(a, b, first, None)
    }

    /// [`Self::line`] whose curve, made the first time, runs from `a` to `b` over `[0, 1]`:
    /// a profile curve's edge, which runs as the curve was given (the pin's sweeps take the
    /// given curves as their edges' curves).
    pub(crate) fn line_along(
        &mut self,
        a: VertexId,
        b: VertexId,
    ) -> Result<(EdgeId, Sense), MakeError> {
        self.line_from(a, b, a, None)
    }

    /// Like [`Self::line_along`], with the displacement known in the construction frame. The
    /// curve then ends within the resolution of `b`'s vertex, not on it to the last digit: off
    /// by the rounding of the two vertices. Where that is more than the resolution, the edge
    /// takes the chord. An edge already made keeps its curve, whatever is asked here.
    pub(crate) fn line_by(
        &mut self,
        a: VertexId,
        b: VertexId,
        displacement: Vec3,
    ) -> Result<(EdgeId, Sense), MakeError> {
        self.line_from(a, b, a, Some(displacement))
    }

    /// The straight edge between `a` and `b`, made the first time with its curve from `start`
    /// (one of them), with the sense of a use that runs from `a` to `b`.
    fn line_from(
        &mut self,
        a: VertexId,
        b: VertexId,
        start: VertexId,
        displacement: Option<Vec3>,
    ) -> Result<(EdgeId, Sense), MakeError> {
        let key = if a < b { (a, b) } else { (b, a) };
        let (e, from) = if let Some(&made) = self.lines.get(&key) {
            made
        } else {
            let end = if start == a { b } else { a };
            let (p, q) = (self.point(start)?, self.point(end)?);
            // Stay with the chord if the supplied vector would miss the stored
            // end outside resolution, or the vertices have rounded together.
            let chord = q - p;
            let step = displacement
                .filter(|&v| {
                    let zone = self.doc.resolution().zone().mm();
                    p != q && (v - chord).length() <= zone && (p + v).distance(q) <= zone
                })
                .unwrap_or(chord);
            let line = Line::new(p, step)?;
            let e = self.edge(Curve::Line(line), unit()?, [start, end])?;
            self.lines.insert(key, (e, start));
            (e, start)
        };
        let sense = if from == a {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        Ok((e, sense))
    }

    /// Adds the face on `surface` whose front is the outside and whose back is the solid,
    /// with `loops` (the first the outer one) of edges in their senses.
    pub(crate) fn face(
        &mut self,
        surface: Surface,
        loops: &[Vec<(EdgeId, Sense)>],
    ) -> Result<FaceId, MakeError> {
        let sides = self.sides()?;
        self.face_between(surface, loops, sides)
    }

    /// Adds the face on `surface` between the shells `sides` (front, back), with `loops` as
    /// [`Self::face`]'s.
    pub(crate) fn face_between(
        &mut self,
        surface: Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        sides: [ShellId; 2],
    ) -> Result<FaceId, MakeError> {
        let records = self.draft.exact_loops(&surface, loops, self.doc)?;
        Ok(self
            .draft
            .add_face(FaceRecord::new(surface, sides, records))?)
    }

    /// [`Self::face_between`] whose uses, loop after loop, run off `surface` by at most `bounds`,
    /// each then widened to hold its pcurve as written ([`lift_gap`]) and never under what
    /// [`Draft::exact_loops`] records itself.
    pub(crate) fn face_within(
        &mut self,
        surface: Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        bounds: Vec<Option<Recorded>>,
        sides: [ShellId; 2],
    ) -> Result<FaceId, MakeError> {
        let defect = || MakeError::Defect(Defect::Interval);
        let mut records = self.draft.exact_loops(&surface, loops, self.doc)?;
        for (u, bound) in records.iter_mut().flat_map(|l| &mut l.uses).zip(bounds) {
            let Some(bound) = bound else { continue };
            let UseGeom::Pcurve { curve: pc, .. } = &u.geom else {
                return Err(defect());
            };
            let (curve, along) = self.curve(u.edge).ok_or_else(defect)?;
            let off = lift_gap(&surface, pc, curve, along)
                .ok_or_else(defect)?
                .max(bound.acc.length().mm());
            if u.bound.as_ref().is_none_or(|b| b.acc.length().mm() < off) {
                u.bound = Some(Arc::new(runs_off_by(off).ok_or_else(defect)?));
            }
        }
        Ok(self
            .draft
            .add_face(FaceRecord::new(surface, sides, records))?)
    }

    /// Adds the face on `surface` whose front is the outside and whose back is the solid, with
    /// loops written out, pcurves and all: for a surface `Draft::exact_loops` has no pcurves
    /// on, where the constructor knows them exactly (a loft's walls on its skin).
    pub(crate) fn face_records(
        &mut self,
        surface: Surface,
        loops: Vec<LoopRecord>,
    ) -> Result<FaceId, MakeError> {
        let sides = self.sides()?;
        Ok(self
            .draft
            .add_face(FaceRecord::new(surface, sides, loops))?)
    }

    /// Adds the face on `surface` whose front is the outside and whose back is the solid, with
    /// `loops` written as [`Draft::fitted_loops`] writes them: each use `given` names takes its
    /// pcurve, any other its exact one, or a fitted one where it has none.
    pub(crate) fn face_fitted(
        &mut self,
        surface: Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        given: &[Given],
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<FaceId, MakeError> {
        let sides = self.sides()?;
        let (records, _) = self
            .draft
            .fitted_loops(&surface, loops, given, self.doc, proofs, budget, stop)?;
        Ok(self
            .draft
            .add_face(FaceRecord::new(surface, sides, records))?)
    }

    /// [`Self::face_records`] between the shells `sides` (front, back).
    pub(crate) fn face_records_between(
        &mut self,
        surface: Surface,
        loops: Vec<LoopRecord>,
        sides: [ShellId; 2],
    ) -> Result<FaceId, MakeError> {
        Ok(self
            .draft
            .add_face(FaceRecord::new(surface, sides, loops))?)
    }

    /// Adds a sheet face on `surface`, with `loops` (the first the outer one) of edges in
    /// their senses, in a shell of its own in the outside region with both sides in it.
    pub(crate) fn sheet_face(
        &mut self,
        surface: Surface,
        loops: &[Vec<(EdgeId, Sense)>],
    ) -> Result<FaceId, MakeError> {
        let shell = self.draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
        let records = self.draft.exact_loops(&surface, loops, self.doc)?;
        Ok(self
            .draft
            .add_face(FaceRecord::new(surface, [shell, shell], records))?)
    }

    /// Checks the draft and finishes it. A refusal is the constructor's own defect.
    /// The document the body is written for.
    pub(crate) const fn doc(&self) -> &'d Document {
        self.doc
    }

    pub(crate) fn finish(self) -> Result<Brep, MakeError> {
        match self.draft.finish(self.doc) {
            Ok((body, _changes)) => Ok(body),
            Err(un) => Err(MakeError::Defect(Defect::Finish(un.cause))),
        }
    }

    /// Puts the fins of `edge` in the radial order `order`, which must hold each of its fins
    /// once: an order the caller has proved.
    pub(crate) fn set_fins(&mut self, edge: EdgeId, order: Vec<Fin>) -> Result<(), MakeError> {
        let adj = self
            .draft
            .adjacency_mut(edge)
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let mut have = adj.fins.clone();
        let mut want = order.clone();
        let key = |f: &Fin| (f.face, f.sense == Sense::Forward);
        have.sort_by_key(key);
        want.sort_by_key(key);
        if have != want {
            return Err(MakeError::Defect(Defect::Interval));
        }
        adj.fins = order;
        Ok(())
    }

    /// The document's resolution.
    pub(crate) fn resolution(&self) -> Resolution {
        self.doc.resolution()
    }

    /// Where the vertex `v` is.
    /// Edge `e`'s curve and interval, if it has one.
    pub(crate) fn curve(&self, e: EdgeId) -> Option<(&Curve, Extent1d)> {
        match self.draft.edge(e)?.shape()? {
            EdgeShape::Curve { curve, interval } => Some((curve, *interval)),
            EdgeShape::Collapsed => None,
        }
    }

    pub(crate) fn point(&self, v: VertexId) -> Result<Point3, MakeError> {
        self.draft
            .vertex(v)
            .map(scx_brep::Vertex::point)
            .ok_or_else(|| MakeError::Defect(Defect::Absent(Absent { entity: v.into() })))
    }
}

/// `[0, 1]`, a straight edge's interval.
fn unit() -> Result<Extent1d, MakeError> {
    Extent1d::new(0.0, 1.0).ok_or(MakeError::Defect(Defect::Interval))
}

/// `off`, an upper bound, as how far an edge or its use runs off its surface; `None` for 0.
pub(crate) fn runs_off_by(off: f64) -> Option<Recorded> {
    (off > 0.0)
        .then(|| {
            Recorded::certified(
                Claim::PcurveOnSurface,
                Method::Interval,
                Length::from_mm(off),
            )
        })
        .flatten()
}

/// An upper bound on how far `curve` over `along` stands off its pcurve `pc` on `surface`, point
/// for point at one parameter, both as they are stored: a line on a plane, or along a cone's
/// generator, where the two are affine and so farthest apart at an end; or a circle on a plane,
/// where they part by `c + x cos t + y sin t`, no more than `|c| + |(|x|, |y|)|`. `None` for any
/// other pair, or no finite bound.
pub(crate) fn lift_gap(
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    along: Extent1d,
) -> Option<f64> {
    let apart = |a: f64, b: f64| -> Option<Vec3<Ivl>> {
        let p = pc.enclose_over(a, b);
        let lifted = surface.box_over(Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)?)?;
        let (lo, hi) = (lifted.min(), lifted.max());
        let lifted = Point3::new(
            Ivl::new(lo.x, hi.x),
            Ivl::new(lo.y, hi.y),
            Ivl::new(lo.z, hi.z),
        );
        Some(lifted - curve.enclose_over(a, b))
    };
    let size = |d: Vec3<Ivl>| (d.x.square() + d.y.square() + d.z.square()).sqrt();
    let gap = match (surface, curve, pc) {
        (Surface::Plane(_), Curve::Line(_), Curve2::Line(_)) => {
            let [a, b] = [along.min(), along.max()].map(|t| apart(t, t).map(|d| size(d).hi));
            a?.max(b?)
        }
        (Surface::Cone(_), Curve::Line(_), Curve2::Line(l)) if l.direction().x == 0.0 => {
            let [a, b] = [along.min(), along.max()].map(|t| apart(t, t).map(|d| size(d).hi));
            a?.max(b?)
        }
        (Surface::Plane(_), Curve::Circle(_), Curve2::Circle(_) | Curve2::Ellipse(_)) => {
            use core::f64::consts::{FRAC_PI_2, PI};
            let near = |t: f64| apart(t, t.next_up());
            let (d0, d1, d2) = (apart(0.0, 0.0)?, near(FRAC_PI_2)?, near(PI)?);
            let half = |v: Vec3<Ivl>| v.map(|c| c * Ivl::from(0.5));
            let (c, x) = (half(d0 + d2), half(d0 - d2));
            let y = d1 - c;
            (size(c) + (size(x).square() + size(y).square()).sqrt()).hi
        }
        _ => return None,
    };
    gap.is_finite().then_some(gap)
}
