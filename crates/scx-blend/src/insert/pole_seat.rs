// Written for solidcorex. Apache-2.0.
//! The poles of a ball's face that a blend takes out of its boundary, and the ball's seam to them,
//! laid again (rows `PF7287`, `PF7447`, `PF7490`).
//!
//! Two ways a pole goes. An upright that runs out of it, rounded, takes the vertex on the pole with
//! it ([`Insert::drop_poles`]): the ball's face then ends at the round's foot, a little way off,
//! and has the pole inside it, where its chart has no direction. And a ball's own seam that ends at
//! a corner is no edge of the corner ([`crate::ball_seam`]), so it is taken off before the blend is
//! drawn ([`Insert::lift_own_seams`]). A face says that a pole is inside it with a seam: a meridian
//! from its boundary to the pole, used both ways, and the pole's line between the two. Nothing of
//! the ball is turned: the seam is the ball's own line at the longitude it had, or `u = 0`.
//!
//! The outline then goes once round the axis and misses closing by the whole turn. The piece of
//! that line from the pole to where the outline first meets it is laid in ([`Insert::seat_poles`]):
//! at a vertex the outline has there, else where it crosses, which splits that edge. A pole an edge
//! runs on over is parted there instead ([`Insert::part_over`]), and one the blend took goes.
//!
//! Which of the poles taken out lies inside is read from the closed loops, not guessed: `u` runs
//! once round a face's boundary for each pole inside it, up round the high one and down round the
//! low one, and a pole that has its seam or its line in the loop cancels its own turn. Only a face
//! whose one open joint misses by the turn of a pole taken out is written; every other draft is
//! left as it is, and the finish and the check read what is written as they read any face.
//!
//! Not here: a NURBS ball; a whole seam, laid by a pass before, whose pole a later pass takes.

use scx_brep::{
    EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, LoopRecord, Origin, UseGeom, VertexId,
};
use scx_curve::{Circle, Curve, Curve2, Line2};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Sphere, Surface, pcurve_of};

use super::{Insert, InsertError, fit_loop, spend, uv_ends};

/// A pole taken out of a ball's face with its vertex.
#[derive(Debug, Clone, Copy)]
pub(super) struct PoleLeft {
    pub(super) face: FaceId,
    pub(super) vertex: VertexId,
    /// The longitude its seam is laid at, in turns.
    pub(super) u: f64,
    /// The seam it had, where that went from a corner ([`Insert::lift_own_seams`]).
    pub(super) seam: Option<EdgeId>,
    /// The edge of its line there. Both edges stay in the draft on no face, and are what is
    /// laid: the seam and the line keep their ids.
    pub(super) line: Option<EdgeId>,
}

/// Where the line `u = 0` meets a loop first from the pole: after which use, and the edge to
/// split there, if it is not at that use's end.
#[derive(Debug, Clone, Copy)]
struct Foot {
    after: usize,
    split: Option<(EdgeId, f64)>,
    at: Point3,
}

/// An edge's crossings with a longitude are not proved.
struct Unproved;

/// The joints of `rec`'s loops open by turns of the axis: each with its loop, and by how many;
/// `None` where a use has no pcurve.
fn open_joints(rec: &scx_brep::FaceRecord) -> Option<Vec<(usize, f64)>> {
    let mut open = Vec::new();
    for (l, lp) in rec.loops.iter().enumerate() {
        for (u, next) in lp.uses.iter().zip(lp.uses.iter().cycle().skip(1)) {
            let ([_, from], [to, _]) = (uv_ends(u)?, uv_ends(next)?);
            let turn = (from.x - to.x).round();
            if turn != 0.0 {
                open.push((l, turn));
            }
        }
    }
    Some(open)
}

/// The line of one longitude of a ball, seen from one of its poles.
struct Meridian {
    centre: Point3,
    radius: f64,
    /// Towards the line on the equator, square to it, and towards the pole.
    x: Vec3,
    y: Vec3,
    z: Vec3,
}

impl Meridian {
    fn of(ball: &Sphere, pole: Point3, u: f64) -> Self {
        let (centre, radius) = (ball.frame().origin(), ball.radius().mm());
        let along = |p: Point3| (p - centre) * radius.recip();
        let x = along(ball.point(Point2::new(u, 0.5)));
        let z = along(pole);
        Self {
            centre,
            radius,
            x,
            y: z.cross(x),
            z,
        }
    }

    /// Whether `p` lies on the line within `zone`, off the axis.
    fn holds(&self, p: Point3, zone: f64) -> bool {
        let d = p - self.centre;
        d.dot(self.y).abs() <= zone && d.dot(self.x) > zone
    }

    /// How near the pole `p` is: its height along the axis.
    fn height(&self, p: Point3) -> f64 {
        (p - self.centre).dot(self.z)
    }

    /// The crossings of `curve` over `over` with the line, nearer the pole than `best`, a vertex
    /// on it, each proved single. `None` where that proves nothing.
    fn crossings(
        &self,
        curve: &Curve,
        over: Extent1d,
        best: Option<Point3>,
        zone: f64,
    ) -> Option<Vec<f64>> {
        let clear = |iv: Extent1d, at: Point3, n: Vec3| curve.plane_crossings(iv, at, n) == Some(0);
        let skip = |iv: Extent1d| {
            let p = curve.point(iv.min());
            // behind the axis
            if (p - self.centre).dot(self.x) < 0.0 && clear(iv, self.centre, self.x) {
                return true;
            }
            let Some(w) = best else { return false };
            // farther from the pole than the vertex
            if self.height(p) < self.height(w) && clear(iv, w, self.z) {
                return true;
            }
            // at the vertex itself: in the box of half a zone about it
            let half = 0.5 * zone;
            [self.x, self.y, self.z].into_iter().all(|n| {
                (p - w).dot(n).abs() < half
                    && clear(iv, w + n * half, n)
                    && clear(iv, w - n * half, n)
            })
        };
        let found = scx_brep::seam::plane_crossings_at(curve, over, self.centre, self.y, skip)?;
        let on = |t: &f64| (curve.point(*t) - self.centre).dot(self.x) > zone;
        Some(found.into_iter().map(|(t, _)| t).filter(on).collect())
    }
}

impl Insert<'_> {
    /// The edge `was`, or a new one, given `shape` between `ends`; a new one derived from `from`.
    fn relaid(
        &mut self,
        was: Option<EdgeId>,
        shape: EdgeShape,
        ends: [VertexId; 2],
        from: VertexId,
    ) -> Result<EdgeId, InsertError> {
        if let Some(id) = was
            && let Some(edge) = self.draft.edge_mut(id)
        {
            edge.shape = shape;
            edge.ends = ends;
            // the ball's own line, exact
            edge.accuracy = None;
            return Ok(id);
        }
        let id = self.draft.add_edge(EdgeGeom::new(shape, ends))?;
        self.draft.derive(id, Origin::Vertex(from))?;
        Ok(id)
    }

    /// A use of `face` along its pole's line from `from` to `to`, on the edge `was` or a new one
    /// at `v`.
    fn pole_line(
        &mut self,
        face: FaceId,
        (v, was): (VertexId, Option<EdgeId>),
        from: Point2,
        to: Point2,
    ) -> Result<EdgeUse, InsertError> {
        let bad = InsertError::Loop { face };
        let line = Line2::new(from, to - from).map_err(|_| bad.clone())?;
        let id = self.relaid(was, EdgeShape::Collapsed, [v, v], v)?;
        let geom = UseGeom::Pcurve {
            curve: Curve2::Line(line),
            interval: Extent1d::new(0.0, 1.0).ok_or(bad)?,
        };
        Ok(EdgeUse::new(id, Sense::Forward, geom))
    }

    /// Takes the balls' own seams at the plan's corners out of their faces, with the lines at the
    /// poles they run to ([`crate::ball_seam`]): the blend is built as off the seam, and
    /// [`Self::seat_poles`] lays them again.
    pub(super) fn lift_own_seams(&mut self) -> Result<(), InsertError> {
        for c in self.plan.corners() {
            for s in c.own_seams() {
                if self.poles_left.iter().any(|l| l.seam == Some(s.seam)) {
                    continue;
                }
                // its longitude, in turns
                let along = self.draft.face(s.face).and_then(|f| {
                    let mut uses = f.record().loops.iter().flat_map(|l| &l.uses);
                    let [at, _] = uv_ends(uses.find(|u| u.edge == s.seam)?)?;
                    Some(at.x - at.x.floor())
                });
                let u = along.ok_or(InsertError::Loop { face: s.face })?;
                let here = s.here.as_deref().unwrap_or_default();
                let gone = |e: EdgeId| e == s.seam || s.collapsed.contains(&e) || here.contains(&e);
                self.draft
                    .edit_face(s.face, |rec| {
                        for l in &mut rec.loops {
                            l.uses.retain(|u| !gone(u.edge));
                        }
                    })
                    .ok_or(InsertError::Loop { face: s.face })?;
                for &x in s.collapsed.iter().skip(1).chain(here.iter().skip(1)) {
                    self.draft.remove_edge(x);
                }
                let left = |vertex, seam, line: &[EdgeId]| PoleLeft {
                    face: s.face,
                    vertex,
                    u,
                    seam,
                    line: line.first().copied(),
                };
                self.poles_left
                    .push(left(s.pole, Some(s.seam), &s.collapsed));
                if s.here.is_some() {
                    self.poles_left.push(left(c.vertex(), None, here));
                }
            }
        }
        Ok(())
    }

    /// Lays a seam to each pole taken out of a ball's face that the face, its loops closed, has
    /// inside it (module docs). A pole outside gets nothing, and one whose seam's foot is not
    /// proved is left: the draft's finish then names the open loop.
    pub(super) fn seat_poles(
        &mut self,
        new_edges: &mut Vec<EdgeId>,
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        let lefts = core::mem::take(&mut self.poles_left);
        for left in &lefts {
            self.close_up(left.face);
            spend(budget, self.stop)?;
            if self.part_over(left, new_edges)? {
                self.on_rim.push(left.vertex);
            }
        }
        // a face's loops turn once round the axis for a pole inside it with no seam yet, and for
        // both not at all, as for neither: then they are all holes
        let done =
            |s: &Self, l: &PoleLeft| s.seated.contains(&l.vertex) || s.on_rim.contains(&l.vertex);
        for _ in 0..2 {
            for (i, left) in lefts.iter().enumerate() {
                if done(self, left) {
                    continue;
                }
                spend(budget, self.stop)?;
                let other = lefts
                    .iter()
                    .enumerate()
                    .find(|&(j, l)| i != j && l.face == left.face && !done(self, l))
                    .map(|(_, l)| l);
                self.seat_pole(*left, other, new_edges)?;
            }
        }
        // the edges no face took again go; and with a pole the blend took its vertex, which is
        // no corner's
        for l in &lefts {
            let used = |s: &Self, e: EdgeId| {
                s.draft
                    .face(l.face)
                    .is_some_and(|f| f.uses().any(|u| u.record().edge == e))
            };
            for e in [l.seam, l.line].into_iter().flatten() {
                if !used(self, e) {
                    self.draft.remove_edge(e);
                }
            }
            if l.seam.is_some() && !self.seated.contains(&l.vertex) {
                self.draft.remove_vertex(l.vertex);
            }
        }
        Ok(())
    }

    /// Writes the loops of the ball's `face` with their joints closed but for the last, where more
    /// than one joint of theirs is open by a turn: two seams taken out of one loop, one to each
    /// pole, leave it a turn off at each, and it goes round the axis once for none or for one.
    fn close_up(&mut self, face: FaceId) {
        let Some(rec) = self.draft.face(face).map(scx_brep::Face::record) else {
            return;
        };
        if open_joints(rec).is_none_or(|open| open.len() < 2) {
            return;
        }
        let domain = rec.surface.domain();
        let mut loops = rec.loops.clone();
        if loops.iter_mut().all(|l| fit_loop(&mut l.uses, 0, &domain)) {
            self.draft.edit_face(face, |r| r.loops = loops);
        }
    }

    /// Where an edge of the ball's face runs on over the pole of `left`, off the chart: parts it
    /// there, writes its piece beyond the pole on the chart, and lays the pole's line between the
    /// two, on the face's side. The pole is then on the face's boundary. Whether it did.
    fn part_over(
        &mut self,
        left: &PoleLeft,
        new_edges: &mut Vec<EdgeId>,
    ) -> Result<bool, InsertError> {
        let zone = self.res.zone().mm();
        let Some((ball, at)) = self.ball_and_pole(left) else {
            return Ok(false);
        };
        let Some(rec) = self.draft.face(left.face).map(|f| f.record().clone()) else {
            return Ok(false);
        };
        // the use, and the parameter where its image leaves the chart
        let over = |u: &EdgeUse| {
            let UseGeom::Pcurve { curve, interval } = &u.geom else {
                return None;
            };
            let ends = [interval.min(), interval.max()];
            ends.into_iter().find_map(|off| {
                let v = curve.point(off).y;
                let beyond = if at.v > 0.5 { v > at.v } else { v < at.v };
                let (pole, t) =
                    beyond.then(|| crate::pole_fault::crossed(&ball, curve, ends, off))??;
                let EdgeShape::Curve { curve: edge, .. } = self.draft.edge(u.edge)?.shape()? else {
                    return None;
                };
                let there = pole.v == at.v && edge.point(t).distance(at.point) <= zone;
                (there && interval.min() < t && t < interval.max()).then_some((t, off > t))
            })
        };
        let mut found = rec
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .filter_map(|u| over(u).map(|(t, late)| (u.edge, t, late)));
        let (Some((edge, t, late)), None) = (found.next(), found.next()) else {
            return Ok(false);
        };
        let face = left.face;
        let bad = InsertError::Loop { face };
        let (w, piece) = self
            .draft
            .split_edge(edge, t)
            .map_err(|_| InsertError::Rib {
                vertex: left.vertex,
            })?;
        self.draft.derive(w, Origin::Vertex(left.vertex))?;
        new_edges.push(piece);
        if self.bendable.contains(&edge) {
            self.bendable.push(piece);
        }
        let beyond = if late { piece } else { edge };
        let rec = self.draft.face(face).ok_or_else(|| bad.clone())?.record();
        let rec = rec.clone();
        let ends = self.use_ends(&rec);
        // the use that comes to the pole; the next one leaves it
        let comes = ends.iter().enumerate().find_map(|(l, e)| {
            let i = e.iter().position(|e| e.is_some_and(|e| e[1] == w))?;
            Some((l, i))
        });
        let (lp, i) = comes.ok_or_else(|| bad.clone())?;
        let mut uses = rec
            .loops
            .get(lp)
            .map(|l| l.uses.clone())
            .ok_or_else(|| bad.clone())?;
        let n = uses.len();
        uses.rotate_left((i + 1) % n);
        let far = uses
            .iter_mut()
            .find(|u| u.edge == beyond)
            .ok_or_else(|| bad.clone())?;
        let on = self.draft.edge(beyond).and_then(|e| match e.shape() {
            Some(EdgeShape::Curve { curve, interval }) => Some((curve.clone(), *interval)),
            _ => None,
        });
        let (curve, interval) = on.ok_or_else(|| bad.clone())?;
        // no one image there (a circle of the ball that is no meridian): left as it is
        let Ok(image) = pcurve_of(&curve, &rec.surface, interval, self.res) else {
            return Ok(false);
        };
        far.geom = UseGeom::Pcurve {
            curve: image,
            interval,
        };
        if !fit_loop(&mut uses, 0, &rec.surface.domain()) {
            return Err(bad);
        }
        let ends = [uses.last(), uses.first()].map(|u| u.and_then(uv_ends));
        let [Some([_, from]), Some([to, _])] = ends else {
            return Err(bad);
        };
        // the face lies left of its loop: back along the high pole's line, on along the low one's
        let on = if at.v > 0.5 { -1.0 } else { 1.0 };
        let turn = ((to.x - from.x) * on).rem_euclid(1.0);
        let line = self.pole_line(
            face,
            (w, left.line),
            Point2::new(from.x, at.v),
            Point2::new(from.x + on * turn, at.v),
        )?;
        uses.push(line);
        self.draft
            .edit_face(face, |r| {
                if let Some(l) = r.loops.get_mut(lp) {
                    l.uses = uses;
                }
            })
            .ok_or(bad)?;
        Ok(true)
    }

    /// The ball of `left`'s face, and the pole of it that `left` is.
    fn ball_and_pole(&self, left: &PoleLeft) -> Option<(Sphere, scx_surface::Pole)> {
        let zone = self.res.zone().mm();
        let Surface::Sphere(ball) = *self.draft.face(left.face)?.surface() else {
            return None;
        };
        let at = self.draft.vertex(left.vertex)?.point();
        let pole = ball
            .poles()
            .into_iter()
            .find(|p| p.point.distance(at) <= zone)?;
        Some((ball, pole))
    }

    fn seat_pole(
        &mut self,
        left: PoleLeft,
        other: Option<&PoleLeft>,
        new_edges: &mut Vec<EdgeId>,
    ) -> Result<(), InsertError> {
        let PoleLeft {
            face,
            vertex: v,
            u: along,
            seam: was,
            line: was_line,
        } = left;
        let zone = self.res.zone().mm();
        let Some((ball, pole)) = self.ball_and_pole(&left) else {
            return Ok(());
        };
        let Some(rec) = self.draft.face(face).map(|f| f.record().clone()) else {
            return Ok(());
        };
        // the one joint open by a turn, the way the face goes round this pole
        let open = match open_joints(&rec).as_deref() {
            Some([]) => None,
            Some(&[one]) => Some(one),
            _ => return Ok(()),
        };
        let up = if pole.v > 0.5 { 1.0 } else { -1.0 };
        let line = Meridian::of(&ball, pole.point, along);
        let foot = match open {
            Some((lp, turn)) if turn == up => match self.foot(&rec, &line, zone) {
                // it runs to the other pole: on the boundary, or not proved to reach it
                Ok(None) => self.on_line(face, &rec, lp, along, new_edges)?,
                found => found.ok().flatten().filter(|f| f.0 == lp),
            },
            // both poles inside, and every loop a hole
            None if let Some(other) = other
                && rec
                    .loops
                    .iter()
                    .all(|l| l.is_outer(&rec.surface) == Some(false)) =>
            {
                match self.foot(&rec, &line, zone) {
                    Ok(None) => return self.whole_seam(&left, &line, other, new_edges),
                    found => found.ok().flatten(),
                }
            }
            _ => return Ok(()),
        };
        let Some((lp, foot)) = foot else {
            return Ok(());
        };
        let bad = InsertError::Loop { face };
        let mut after = foot.after;
        let w = if let Some((e, t)) = foot.split {
            let (w, piece) = self
                .draft
                .split_edge(e, t)
                .map_err(|_| InsertError::Rib { vertex: v })?;
            new_edges.push(piece);
            if self.bendable.contains(&e) {
                self.bendable.push(piece);
            }
            w
        } else {
            let now = self.draft.face(face).ok_or_else(|| bad.clone())?;
            let ends = self.use_ends(now.record());
            ends.get(lp)
                .and_then(|e| e.get(after))
                .copied()
                .flatten()
                .map(|e| e[1])
                .ok_or_else(|| bad.clone())?
        };
        let rec = self
            .draft
            .face(face)
            .ok_or_else(|| bad.clone())?
            .record()
            .clone();
        if foot.split.is_some() {
            // the split parts one use in two: the seam goes between them
            let ends = self.use_ends(&rec);
            after = ends
                .get(lp)
                .and_then(|e| e.iter().position(|e| e.is_some_and(|e| e[1] == w)))
                .ok_or_else(|| bad.clone())?;
        }
        let mut uses = rec
            .loops
            .get(lp)
            .map(|l| l.uses.clone())
            .ok_or_else(|| bad.clone())?;
        let n = uses.len();
        uses.rotate_left((after + 1) % n);
        let domain = rec.surface.domain();
        // the loop from the seam's foot round to it, on the turn from its longitude on
        let start = along + if up > 0.0 { 0.0 } else { 1.0 };
        let first = uses.first_mut().ok_or_else(|| bad.clone())?;
        let [a, _] = uv_ends(first).ok_or_else(|| bad.clone())?;
        if let UseGeom::Pcurve { curve, .. } = &mut first.geom {
            let by = [(start - a.x).round(), 0.0];
            let periods = [domain.u.period(), domain.v.period()];
            *curve = scx_brep::pcurve::shifted(curve, by, periods).ok_or_else(|| bad.clone())?;
        }
        if !fit_loop(&mut uses, 0, &domain) {
            return Err(bad);
        }
        let seam = self
            .lay(&line, foot.at, [w, v], was)
            .ok_or_else(|| bad.clone())?;
        new_edges.push(seam.0);
        // back where it began, or a turn on
        let end = uses.last().and_then(uv_ends).ok_or_else(|| bad.clone())?[1].x;
        let end = start + (end - start).round();
        let there = self
            .seam_use(face, seam, end, Sense::Forward)
            .ok_or_else(|| bad.clone())?;
        let back = self
            .seam_use(face, seam, end - up, Sense::Reversed)
            .ok_or_else(|| bad.clone())?;
        let across = self.pole_line(
            face,
            (v, was_line),
            Point2::new(end, pole.v),
            Point2::new(end - up, pole.v),
        )?;
        uses.extend([there, across, back]);
        self.draft
            .edit_face(face, |r| {
                if let Some(l) = r.loops.get_mut(lp) {
                    l.uses = uses;
                }
            })
            .ok_or(bad)?;
        self.seated.push(v);
        Ok(())
    }

    /// The foot of the seam at longitude `along` on the other pole's line in the loop `lp` of the
    /// ball's face `rec`, where the boundary runs through that pole: the line is parted there.
    /// `None` where the loop has no such line, or the seam would leave the pole off the face.
    fn on_line(
        &mut self,
        face: FaceId,
        rec: &scx_brep::FaceRecord,
        lp: usize,
        along: f64,
        new_edges: &mut Vec<EdgeId>,
    ) -> Result<Option<(usize, Foot)>, InsertError> {
        let bad = InsertError::Loop { face };
        let lines = rec.loops.get(lp).map_or(&[][..], |l| &l.uses);
        let mut lines = lines.iter().enumerate().filter(|(_, u)| {
            let shape = self.draft.edge(u.edge).and_then(|e| e.shape().cloned());
            matches!(shape, Some(EdgeShape::Collapsed))
        });
        let (Some((i, line)), None) = (lines.next(), lines.next()) else {
            return Ok(None);
        };
        let (Some([a, b]), Some(w)) = (
            uv_ends(line),
            self.draft.edge(line.edge).map(|e| e.ends()[0]),
        ) else {
            return Ok(None);
        };
        let at = self.draft.vertex(w).map(scx_brep::Vertex::point);
        let at = at.ok_or_else(|| bad.clone())?;
        // the copy of the longitude the line runs over
        let u = along + (f64::midpoint(a.x, b.x) - along).round();
        if (u - a.x) * (b.x - u) <= 0.0 {
            return Ok(None);
        }
        let mid = Point2::new(u, a.y);
        let old = line.edge;
        let first = self.pole_line(face, (w, Some(old)), a, mid)?;
        let second = self.pole_line(face, (w, None), mid, b)?;
        new_edges.push(second.edge);
        self.draft
            .edit_face(face, |r| {
                if let Some(l) = r.loops.get_mut(lp) {
                    l.uses.splice(i..=i, [first, second]);
                }
            })
            .ok_or(bad)?;
        let (after, split) = (i, None);
        Ok(Some((lp, Foot { after, split, at })))
    }

    /// The ball's whole seam from the pole of `left` to the one at `other`, which meets none of
    /// the face's loops: its own loop, round the ball.
    fn whole_seam(
        &mut self,
        left: &PoleLeft,
        line: &Meridian,
        other: &PoleLeft,
        new_edges: &mut Vec<EdgeId>,
    ) -> Result<(), InsertError> {
        let face = left.face;
        let bad = || InsertError::Loop { face };
        let v = left.vertex;
        let (_, pole) = self.ball_and_pole(left).ok_or_else(bad)?;
        let up = if pole.v > 0.5 { 1.0 } else { -1.0 };
        let from = line.centre - line.z * line.radius;
        let seam = self
            .lay(line, from, [other.vertex, v], left.seam.or(other.seam))
            .ok_or_else(bad)?;
        new_edges.push(seam.0);
        let end = left.u + if up > 0.0 { 1.0 } else { 0.0 };
        let there = self.seam_use(face, seam, end, Sense::Forward);
        let back = self.seam_use(face, seam, end - up, Sense::Reversed);
        let across = |s: &mut Self, l: &PoleLeft, at: f64, [a, b]: [f64; 2]| {
            s.pole_line(
                face,
                (l.vertex, l.line),
                Point2::new(a, at),
                Point2::new(b, at),
            )
        };
        let near = across(self, left, pole.v, [end, end - up])?;
        let far = across(self, other, 1.0 - pole.v, [end - up, end])?;
        let ring = vec![there.ok_or_else(bad)?, near, back.ok_or_else(bad)?, far];
        self.draft
            .edit_face(face, |r| r.loops.insert(0, LoopRecord::new(ring)))
            .ok_or_else(bad)?;
        self.seated.extend([v, other.vertex]);
        Ok(())
    }

    /// The use of the laid `seam` on the ball's `face`, on the turn that has it at `u`.
    fn seam_use(
        &self,
        face: FaceId,
        (seam, over): (EdgeId, Extent1d),
        u: f64,
        sense: Sense,
    ) -> Option<EdgeUse> {
        let surface = self.draft.face(face)?.surface();
        let edge = self.draft.edge(seam)?;
        let EdgeShape::Curve { curve, .. } = edge.shape()? else {
            return None;
        };
        let on = pcurve_of(curve, surface, over, self.res).ok()?;
        let domain = surface.domain();
        let by = [(u - on.point(over.min()).x).round(), 0.0];
        let periods = [domain.u.period(), domain.v.period()];
        let geom = UseGeom::Pcurve {
            curve: scx_brep::pcurve::shifted(&on, by, periods)?,
            interval: over,
        };
        Some(EdgeUse::new(seam, sense, geom))
    }

    /// Where `line` first meets the loops of the ball's face `rec` from the pole, and which loop;
    /// `None` where it meets none.
    fn foot(
        &self,
        rec: &scx_brep::FaceRecord,
        line: &Meridian,
        zone: f64,
    ) -> Result<Option<(usize, Foot)>, Unproved> {
        let ends = self.use_ends(rec);
        let mut best: Option<(usize, Foot)> = None;
        let nearer = |p: Point3, best: &Option<(usize, Foot)>| {
            best.is_none_or(|(_, b)| line.height(p) > line.height(b.at))
        };
        for (l, e) in ends.iter().enumerate() {
            for (after, e) in e.iter().enumerate() {
                let at = e
                    .and_then(|e| self.draft.vertex(e[1]))
                    .ok_or(Unproved)?
                    .point();
                if line.holds(at, zone) && nearer(at, &best) {
                    let split = None;
                    best = Some((l, Foot { after, split, at }));
                }
            }
        }
        let vertex = best.map(|b| b.1.at);
        // a seam the face has already lies along the line, and its end is a vertex seen above;
        // or along another meridian, which meets the line at a pole only
        let seam = |e: EdgeId| {
            let uses = rec.loops.iter().flat_map(|l| &l.uses);
            let meridian = |v: VertexId| {
                self.draft.vertex(v).is_some_and(|v| {
                    let d = v.point() - line.centre;
                    line.holds(v.point(), zone) || (d - line.z * d.dot(line.z)).length() <= zone
                })
            };
            uses.filter(|u| u.edge == e).count() > 1
                && self
                    .draft
                    .edge(e)
                    .is_some_and(|e| e.ends().into_iter().all(meridian))
        };
        for (l, loop_) in rec.loops.iter().enumerate() {
            for (after, u) in loop_.uses.iter().enumerate() {
                if seam(u.edge) {
                    continue;
                }
                let EdgeShape::Curve { curve, interval } = self
                    .draft
                    .edge(u.edge)
                    .and_then(scx_brep::Edge::shape)
                    .ok_or(Unproved)?
                else {
                    continue;
                };
                for t in line
                    .crossings(curve, *interval, vertex, zone)
                    .ok_or(Unproved)?
                {
                    let at = curve.point(t);
                    if nearer(at, &best) {
                        let split = Some((u.edge, t));
                        best = Some((l, Foot { after, split, at }));
                    }
                }
            }
        }
        Ok(best)
    }

    /// The seam's edge along `line` from its foot `at` to the pole, between `ends`; with its
    /// interval, the latitude towards the pole.
    fn lay(
        &mut self,
        line: &Meridian,
        at: Point3,
        ends: [VertexId; 2],
        was: Option<EdgeId>,
    ) -> Option<(EdgeId, Extent1d)> {
        let plane = Frame::new(line.centre, -line.y, line.x)?;
        let radius = scx_num::units::Length::from_mm(line.radius);
        let circle = Circle::new(plane, radius, Sense::Forward).ok()?;
        let d = at - line.centre;
        let from = fmath::atan2(d.dot(line.z), d.dot(line.x));
        let interval = Extent1d::new(from, core::f64::consts::FRAC_PI_2)?;
        let shape = EdgeShape::Curve {
            curve: Curve::Circle(circle),
            interval,
        };
        let id = self.relaid(was, shape, ends, ends[1]).ok()?;
        Some((id, interval))
    }
}
