// Written for solidcorex. Apache-2.0.
//! A seam's end the move passes on its rim goes on to the edge the seam now ends at (row
//! `PF9303`, the pin's `periodic_boundary_end` and `reconstruct_periodic_boundaries`, #19714,
//! #22792, #38484).
//!
//! A cup with a notch in its rim, near the wall's seam. The wall is bounded there by the
//! rim's arc up to the notch, the notch's side and its floor. The seam ends on the rim, where
//! it cuts the rim's circle in two arcs. A wall moved in with the notch grown brings the
//! notch's corner past the seam: the short arc between them is gone, and the seam, coming up
//! the wall, meets the notch's floor. The other way round, a seam that ends on the floor ends
//! on the rim once the notch has shrunk past it.
//!
//! So too where the seam ended at a corner, the notch's side standing on it: the moved corner
//! leaves the seam, which ends on the notch's floor or on the rim.
//!
//! A seam is a cut of the face's chart and bounds nothing, so its end is wherever it first
//! meets the face's outline. The rim's two arcs become one, from the corner that passed, and
//! the edge the seam meets is cut there. The seam's curve is not turned: it is the moved
//! surface's own.
//!
//! Decided before anything is built, from the moved curves and corners: which arcs have lost
//! their whole length to a corner that passed ([`Work::signed_runs`]), and the one place the
//! seam's curve, going the way the old seam ran from its other end, meets the rest of the
//! outline. A notch's side that lies along the seam is one such place, from its floor's corner
//! up. Where the seam meets the outline again beyond, or not at all (it has left the face),
//! nothing is changed and the arc is refused as before
//! ([`ReplaceRefusal::SeamPassed`](super::ReplaceRefusal)). So is every seam but a ruling (a
//! straight one): on a circle both ways round lead to the old end.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Absent, Brep, Draft, EdgeId, EdgeShape, EdgeUse, FaceId, SplitError, VertexId};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::CurveSurfaceHit;

use super::{GapCause, NewCurve, SignedRuns, Work, absent, flip};
use crate::error::{LocalDefect, LocalError};

/// Where a seam ends now.
enum Onto {
    /// At a corner of the outline.
    Corner(VertexId),
    /// Inside an edge of the outline, at its curve's parameter.
    Edge(EdgeId, f64),
}

/// One end of a seam that goes on along its face's outline (module docs).
pub(super) struct SeamEnd {
    face: FaceId,
    seam: EdgeId,
    /// The seam's end; it moves with the seam.
    end: VertexId,
    /// The rim it cut in two arcs; `None` where it ended at a corner, which stays.
    rim: Option<Rim>,
    onto: Onto,
}

impl SeamEnd {
    /// The arc that is gone, if one is.
    pub(super) fn gone(&self) -> Option<EdgeId> {
        self.rim.map(|r| r.gone)
    }
}

/// The two arcs in which a seam's end cuts a rim: `gone` has lost its length, and `stays` runs
/// from `corner`, the other end of `gone`.
#[derive(Clone, Copy)]
struct Rim {
    gone: EdgeId,
    stays: EdgeId,
    corner: VertexId,
}

impl Rim {
    /// Whether the two take an arc from one another.
    fn touches(&self, o: &Self) -> bool {
        o.stays == self.gone || o.gone == self.stays || o.stays == self.stays
    }
}

/// A seam's end that leaves the place it had in its face's outline.
struct Loose {
    face: FaceId,
    seam: EdgeId,
    end: VertexId,
    rim: Option<Rim>,
    /// The gap left where the seam meets nothing; `None` where the arc's own run says it
    /// ([`SignedRuns::refusal`](super::SignedRuns)).
    gap: Option<GapCause>,
}

/// The arc `gone` of `body`, one of the two in which the end of a straight seam cuts a rim: three
/// edges meet there, the seam and two arcs between the seam's face and one other.
fn lost(body: &Brep, gone: EdgeId) -> Option<(Loose, Rim)> {
    let arc = body.edge(gone)?;
    let of = |e: scx_brep::Edge<'_>| {
        let mut fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        fs.sort_unstable();
        fs
    };
    let sides = of(arc);
    let ends = arc.ends();
    let mut found = None;
    for (end, corner) in [(ends[0], ends[1]), (ends[1], ends[0])] {
        let mut seam = None;
        let mut stays = None;
        let round: BTreeSet<EdgeId> = body.vertex(end)?.edges().map(scx_brep::Edge::id).collect();
        if round.len() != 3 || end == corner {
            continue;
        }
        for &e in round.iter().filter(|&&e| e != gone) {
            let fs = of(body.edge(e)?);
            match fs.as_slice() {
                [f, g] if f == g && sides.contains(f) => {
                    let ruled = matches!(body.edge(e)?.shape(), EdgeShape::Curve { curve, .. }
                        if matches!(curve, Curve::Line(_)));
                    seam = ruled.then_some((e, *f));
                }
                _ if fs == sides => stays = Some(e),
                _ => {}
            }
        }
        if let (Some((seam, face)), Some(stays)) = (seam, stays) {
            // an arc between two seams' ends has no corner that passed
            if found.is_some() {
                return None;
            }
            let rim = Rim {
                gone,
                stays,
                corner,
            };
            let loose = Loose {
                face,
                seam,
                end,
                rim: Some(rim),
                gap: None,
            };
            found = Some((loose, rim));
        }
    }
    found
}

/// `uses`, one round of a loop, parted at the end `end` of `seam`: the run from the use that
/// leaves it along the seam to the one that comes back, and the rest of the outline.
fn parted(
    uses: &[EdgeUse],
    seam: EdgeId,
    leaves: impl Fn(&EdgeUse) -> bool,
) -> Option<(Vec<EdgeUse>, Vec<EdgeUse>)> {
    let first = uses.iter().position(|u| u.edge == seam && leaves(u))?;
    let mut round: Vec<EdgeUse> = uses.iter().skip(first).cloned().collect();
    round.extend(uses.iter().take(first).cloned());
    let back = round.iter().position(|u| u.edge == seam && !leaves(u))?;
    let rest = round.split_off(back + 1);
    Some((round, rest))
}

/// What the replacement has worked out when the seams' ends are decided.
#[derive(Clone, Copy)]
pub(super) struct Moved<'a> {
    /// The arcs' new runs.
    pub(super) runs: &'a SignedRuns,
    /// The changed edges' new curves.
    pub(super) curves: &'a BTreeMap<EdgeId, NewCurve>,
    /// The vertices another change places.
    pub(super) decided: &'a BTreeSet<VertexId>,
    /// The box the new surfaces are met in.
    pub(super) corners: Option<&'a [Point3; 8]>,
}

/// The seams' ends their corners left ([`Work::left_corners`]).
pub(super) struct Left(Vec<Loose>);

impl Left {
    /// Whether `seam` is met only once its end is found.
    pub(super) fn holds(&self, seam: EdgeId) -> bool {
        self.0.iter().any(|l| l.seam == seam)
    }
}

impl Work<'_, '_> {
    /// The straight seams among `touched` whose end at a corner of their face's outline is left by the
    /// corner (module docs), each with that end: three faces or more place the corner, off
    /// the seam's moved curve.
    // perf: nothing but its edges' fins read for a seam that ends on a rim or on another
    // seam; else one foot on the seam's curve.
    pub(super) fn left_corners(
        &mut self,
        touched: &BTreeSet<EdgeId>,
        curves: &BTreeMap<EdgeId, NewCurve>,
        decided: &BTreeSet<VertexId>,
        vertices: &BTreeMap<VertexId, Point3>,
    ) -> Result<Left, LocalError> {
        let body = self.body;
        let mut out = Vec::new();
        for &seam in touched {
            let edge = body.edge(seam).ok_or_else(|| absent(seam.into()))?;
            let mut fins = edge.fins().map(|f| f.face);
            let (Some(face), Some(other), None) = (fins.next(), fins.next(), fins.next()) else {
                continue;
            };
            let [v0, v1] = edge.ends();
            if face != other || v0 == v1 {
                continue;
            }
            let line = match (curves.get(&seam), edge.shape()) {
                (Some(NewCurve::Seam(c)), _) => c.clone(),
                (None, EdgeShape::Curve { curve, .. }) => curve.clone(),
                _ => continue,
            };
            if !matches!(line, Curve::Line(_)) {
                continue;
            }
            for end in [v0, v1] {
                let Some(&p) = vertices.get(&end).filter(|_| !decided.contains(&end)) else {
                    continue;
                };
                let at = body.vertex(end).ok_or_else(|| absent(end.into()))?;
                let mut beyond = BTreeSet::new();
                let mut sides = 0;
                for e in at.edges().filter(|e| e.id() != seam) {
                    let mut on = e.fins().map(|f| f.face);
                    match (on.next(), on.next(), on.next()) {
                        (Some(f), Some(g), None) if f != g => {
                            sides += usize::from(f == face || g == face);
                            beyond.extend([f, g]);
                        }
                        // another seam, or an edge of a sheet, ends there too
                        _ => sides = usize::MAX / 2,
                    }
                }
                if sides != 2 || beyond.len() < 3 {
                    continue;
                }
                let inv = self.feet.invert(&line, p, None, self.budget, self.stop)?;
                let foot = inv.foot();
                if foot.distance > self.tol {
                    out.push(Loose {
                        face,
                        seam,
                        end,
                        rim: None,
                        gap: Some(GapCause::NoPoint { vertex: end }),
                    });
                }
            }
        }
        Ok(Left(out))
    }

    /// The arcs among `touched` on a closed curve, between a seam's end and a corner
    /// ([`lost`]), whose two ends the move brings to one place: the corner has just reached
    /// the seam.
    // perf: one distance per open arc on a closed curve; the vertices' edges only where it is
    // within the zone.
    pub(super) fn met_arcs(
        &self,
        touched: &BTreeSet<EdgeId>,
        decided: &BTreeSet<VertexId>,
        vertices: &BTreeMap<VertexId, Point3>,
    ) -> Result<BTreeSet<EdgeId>, LocalError> {
        let mut out = BTreeSet::new();
        for &e in touched {
            let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
            let [v0, v1] = edge.ends();
            let turns = matches!(edge.shape(), EdgeShape::Curve { curve, .. }
                if curve.domain().period().is_some());
            if v0 == v1 || !turns || decided.contains(&v0) || decided.contains(&v1) {
                continue;
            }
            let apart = self
                .place(v0, vertices)?
                .distance(self.place(v1, vertices)?);
            if apart <= self.res.zone().mm() && lost(self.body, e).is_some() {
                out.insert(e);
            }
        }
        Ok(out)
    }

    /// The seams' ends that go on (module docs), with `vertices` and `edges` brought to them:
    /// each gone arc is taken out, and the seam and the arc that stays run to their new ends.
    /// An end in `decided` is another change's. A seam in `left` that meets nothing leaves the
    /// gap refused.
    // perf: nothing where no arc lost its length and no corner left its seam; else, per such
    // end, the seam's meetings with each edge of the outline.
    pub(super) fn seam_ends(
        &mut self,
        left: Left,
        met: &BTreeSet<EdgeId>,
        moved: &Moved<'_>,
        vertices: &mut BTreeMap<VertexId, Point3>,
        edges: &mut BTreeMap<EdgeId, (Curve, Extent1d)>,
    ) -> Result<Vec<SeamEnd>, LocalError> {
        let body = self.body;
        let &Moved {
            runs,
            curves,
            decided,
            corners,
        } = moved;
        let mut loose = left.0;
        let mut rims: Vec<Rim> = Vec::new();
        for (&gone, &(run, speed)) in &runs.open {
            if run * speed > self.tol {
                continue;
            }
            let Some((l, rim)) = lost(body, gone) else {
                continue;
            };
            let clash = rims.iter().any(|o| rim.touches(o));
            let stays = runs.open.get(&rim.stays).map_or(0.0, |r| r.0);
            if clash
                || decided.contains(&l.end)
                || decided.contains(&rim.corner)
                || (stays + run) * speed <= self.tol
            {
                continue;
            }
            rims.push(rim);
            loose.push(l);
        }
        for &gone in met {
            let vanishes = GapCause::EdgeVanishes { edge: gone };
            let turns = |w: &mut Self| -> Result<Option<Loose>, LocalError> {
                let Some((mut l, rim)) = lost(body, gone) else {
                    return Ok(None);
                };
                let Some((curve, _)) = edges.get(&rim.stays) else {
                    return Ok(None);
                };
                let Some(per) = curve.domain().period() else {
                    return Ok(None);
                };
                let [v0, v1] = body.edge(gone).ok_or_else(|| absent(gone.into()))?.ends();
                let mut now = [0.0; 2];
                for (t, v) in now.iter_mut().zip([v0, v1]) {
                    let p = w.place(v, vertices)?;
                    *t = w.feet.invert(curve, p, None, w.budget, w.stop)?.foot().at;
                }
                // its ends are one place: it has nothing left, or has grown to the whole turn
                let run = w.signed_run(gone, (curve, per), now)?;
                l.gap = Some(vanishes);
                Ok((run.abs() < 0.5 * per).then_some(l))
            };
            let clash = |l: &Loose| rims.iter().any(|o| l.rim.is_some_and(|r| r.touches(o)));
            let Some(l) = turns(self)?.filter(|l| !clash(l)) else {
                return Err(super::gap(self.around(gone)?, vanishes).into());
            };
            rims.extend(l.rim);
            loose.push(l);
        }
        // where each seam's ends are now, both of one seam together
        let mut now: BTreeMap<EdgeId, BTreeMap<VertexId, Point3>> = BTreeMap::new();
        let mut out: Vec<SeamEnd> = Vec::new();
        for l in loose {
            // an edge another seam already cuts holds no second cut
            let free = |onto: &Onto| {
                !matches!(onto, Onto::Edge(e, _)
                    if out.iter().any(|o| matches!(o.onto, Onto::Edge(x, _) if x == *e)))
            };
            let met = self.seam_meets(&l, curves, corners, vertices, edges)?;
            let Some(onto) = met.filter(free) else {
                let Some(cause) = l.gap else {
                    continue;
                };
                return Err(super::gap(vec![l.face], cause).into());
            };
            let at = match onto {
                Onto::Corner(v) => self.place(v, vertices)?,
                Onto::Edge(e, t) => edges.get(&e).ok_or_else(|| absent(e.into()))?.0.point(t),
            };
            if let Some(rim) = l.rim {
                let mut rewired = vertices.clone();
                rewired.insert(l.end, self.place(rim.corner, vertices)?);
                let stays = self.edge(rim.stays, curves.get(&rim.stays), &rewired)?;
                edges.insert(rim.stays, stays);
                edges.remove(&rim.gone);
                vertices.insert(l.end, at);
            }
            let ends = now.entry(l.seam).or_default();
            ends.insert(l.end, at);
            let mut placed = vertices.clone();
            placed.extend(ends.iter().map(|(v, p)| (*v, *p)));
            let seam = self.edge(l.seam, curves.get(&l.seam), &placed)?;
            edges.insert(l.seam, seam);
            out.push(SeamEnd {
                face: l.face,
                seam: l.seam,
                end: l.end,
                rim: l.rim,
                onto,
            });
        }
        Ok(out)
    }

    /// Where vertex `v` stands: its new place, or its own.
    fn place(
        &self,
        v: VertexId,
        vertices: &BTreeMap<VertexId, Point3>,
    ) -> Result<Point3, LocalError> {
        match vertices.get(&v) {
            Some(&p) => Ok(p),
            None => Ok(self.body.vertex(v).ok_or_else(|| absent(v.into()))?.point()),
        }
    }

    /// The one place `l`'s straight seam meets the rest of its face's outline, going from the
    /// seam's other end the way the old seam ran: a corner, a place inside an edge, or the
    /// first corner of a stretch of the outline that lies along the seam, each corner joined to
    /// the next by a straight edge. `None` where it meets none, meets an edge that did not
    /// move, or meets the outline anywhere else.
    fn seam_meets(
        &mut self,
        l: &Loose,
        curves: &BTreeMap<EdgeId, NewCurve>,
        corners: Option<&[Point3; 8]>,
        vertices: &BTreeMap<VertexId, Point3>,
        edges: &BTreeMap<EdgeId, (Curve, Extent1d)>,
    ) -> Result<Option<Onto>, LocalError> {
        let body = self.body;
        let Some(corners) = corners else {
            return Ok(None);
        };
        let seam = body.edge(l.seam).ok_or_else(|| absent(l.seam.into()))?;
        let line = match (curves.get(&l.seam), seam.shape()) {
            (Some(NewCurve::Seam(c)), _) => c.clone(),
            (None, EdgeShape::Curve { curve, .. }) => curve.clone(),
            _ => return Ok(None),
        };
        let [v0, v1] = seam.ends();
        if v0 == v1 || !matches!(line, Curve::Line(_)) {
            return Ok(None);
        }
        let line = &line;
        let other = if v0 == l.end { v1 } else { v0 };
        let from = {
            let p = self.place(other, vertices)?;
            let inv = self.feet.invert(line, p, None, self.budget, self.stop)?;
            inv.foot().at
        };
        // the way the old seam ran from its other end to this one
        let old = |v: VertexId| body.vertex(v).ok_or_else(|| absent(v.into()));
        let ran = old(l.end)?.point() - old(other)?.point();
        let along_line = line.jet::<1>(from, Approach::Above).d[0];
        let towards = ran.dot(along_line);
        // square to its old way, to the tolerance, the line shows no side to go on to; nor does a
        // rate that is not a number
        let square = self.tol * along_line.length();
        if towards.is_nan() || towards.abs() <= square {
            return Ok(None);
        }
        let way = towards.signum();
        let along = |t: f64| (t - from) * way;
        let slack = self.tol / along_line.length().max(f64::MIN_POSITIVE);
        let face = body.face(l.face).ok_or_else(|| absent(l.face.into()))?;
        let leaves = |u: &EdgeUse| (u.sense == Sense::Forward) == (v0 == l.end);
        let Some((_, rest)) = face
            .record()
            .loops
            .iter()
            .find_map(|lp| parted(&lp.uses, l.seam, leaves))
        else {
            return Ok(None);
        };
        let mut met: Vec<(f64, Onto)> = Vec::new();
        let mut round: BTreeMap<VertexId, usize> = BTreeMap::new();
        let gone = |e: EdgeId| l.rim.is_some_and(|r| r.gone == e);
        let stays = |e: EdgeId| l.rim.is_some_and(|r| r.stays == e);
        for u in rest.iter().filter(|u| !gone(u.edge)) {
            let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            for v in edge.ends() {
                *round
                    .entry(l.rim.filter(|_| v == l.end).map_or(v, |r| r.corner))
                    .or_default() += 1;
            }
        }
        // the straight edges that bound the face, by their ends
        let mut straight: Vec<[VertexId; 2]> = Vec::new();
        for u in rest.iter().filter(|u| !gone(u.edge) && !stays(u.edge)) {
            let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            let curve = match (edges.get(&u.edge), edge.shape()) {
                (Some((c, _)), _) => c,
                (None, EdgeShape::Curve { curve, .. }) => curve,
                _ => continue,
            };
            if matches!(curve, Curve::Line(_)) {
                straight.push(edge.ends());
            }
        }
        let mut places = Vec::new();
        for (&v, &uses) in &round {
            let p = self.place(v, vertices)?;
            places.push(p);
            let inv = self.feet.invert(line, p, None, self.budget, self.stop)?;
            let foot = inv.foot();
            let d = along(foot.at);
            if foot.distance <= self.tol && d > slack {
                // a corner the outline passes twice says nothing of where the seam goes in
                if uses != 2 {
                    return Ok(None);
                }
                met.push((d, Onto::Corner(v)));
            }
        }
        for u in rest.iter().filter(|u| !gone(u.edge) && !stays(u.edge)) {
            let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            // a second seam in the outline says nothing of where this one goes
            let Some(beyond) = edge.fins().map(|f| f.face).find(|&f| f != l.face) else {
                return Ok(None);
            };
            let surface = self.surface_of(beyond)?.clone();
            let near = places.first().copied().unwrap_or(corners[0]);
            let Some(hits) = self.curve_hits(line, &surface, near, corners)? else {
                return Ok(None);
            };
            let old = match edge.shape() {
                EdgeShape::Curve { curve, interval } => (curve.clone(), *interval),
                EdgeShape::Collapsed => continue,
            };
            let moved = edges.get(&u.edge);
            let (curve, ivl) = moved.unwrap_or(&old);
            // where the seam lies on the face beyond, a straight edge as far from it at both
            // ends is along it, or beside it and never meets it; of another nothing is known
            let mut beside = matches!(curve, Curve::Line(_));
            let mut off: Option<Vec3> = None;
            for v in edge.ends() {
                let v = l.rim.filter(|_| v == l.end).map_or(v, |r| r.corner);
                let p = self.place(v, vertices)?;
                let inv = self.feet.invert(line, p, None, self.budget, self.stop)?;
                let away = p - line.point(inv.foot().at);
                beside &= off.is_none_or(|o| (o - away).length() <= self.tol);
                off = Some(away);
            }
            for hit in hits {
                let CurveSurfaceHit::Point { t, point: p, .. } = hit else {
                    if beside {
                        continue;
                    }
                    return Ok(None);
                };
                let d = along(t);
                if d <= slack || places.iter().any(|q| q.distance(p) <= self.tol) {
                    continue;
                }
                let inv = self.feet.invert(curve, p, None, self.budget, self.stop)?;
                let foot = inv.foot();
                if foot.distance > self.tol || !self.on_run(curve, ivl, foot.at) {
                    continue;
                }
                if moved.is_none() {
                    return Ok(None);
                }
                let at = curve.domain().period().map_or(foot.at, |per| {
                    ivl.min() + (foot.at - ivl.min()).rem_euclid(per)
                });
                if !(at > ivl.min() && at < ivl.max()) {
                    return Ok(None);
                }
                met.push((d, Onto::Edge(u.edge, at)));
            }
        }
        met.sort_by(|a, b| a.0.total_cmp(&b.0));
        // past the first place the outline may only go on along the seam, corner to corner
        let one = met.windows(2).all(|w| match w {
            [(_, Onto::Corner(a)), (_, Onto::Corner(b))] => {
                straight.iter().any(|e| e == &[*a, *b] || e == &[*b, *a])
            }
            _ => false,
        });
        Ok(met.into_iter().next().map(|m| m.1).filter(|_| one))
    }
}

/// Writes the seams' new ends into `draft`, whose edges have their new curves and whose gone
/// arcs are already out: the arc that stays ends at the corner, the edge the seam meets is cut
/// there, and the seam's run is put into the outline at its end.
pub(super) fn build(draft: &mut Draft, ends: &[SeamEnd]) -> Result<(), LocalError> {
    for s in ends {
        if let Some(rim) = s.rim {
            flip::rewire(draft, s.end, rim.corner, Some(rim.stays))?;
        }
        let at = match s.onto {
            Onto::Corner(v) => {
                flip::rewire(draft, s.end, v, Some(s.seam))?;
                if s.rim.is_some() {
                    draft
                        .merge_vertex(s.end, v)
                        .ok_or_else(|| absent(s.end.into()))?;
                }
                v
            }
            Onto::Edge(e, t) => {
                let (cut, piece) = draft.split_edge(e, t).map_err(|why| match why {
                    SplitError::Full(t) => LocalDefect::Full(t),
                    _ => LocalDefect::Absent(Absent { entity: e.into() }),
                })?;
                if s.rim.is_some() {
                    for x in [e, piece] {
                        flip::rewire(draft, cut, s.end, Some(x))?;
                    }
                    draft
                        .merge_vertex(cut, s.end)
                        .ok_or_else(|| absent(cut.into()))?;
                    s.end
                } else {
                    flip::rewire(draft, s.end, cut, Some(s.seam))?;
                    cut
                }
            }
        };
        let ends_of = |draft: &Draft, e: EdgeId| {
            let edge = draft.edge(e).ok_or_else(|| absent(e.into()))?;
            Ok::<_, LocalError>(edge.geometry().ends)
        };
        let forward = ends_of(draft, s.seam)?[0] == at;
        let rec = draft
            .face(s.face)
            .ok_or_else(|| absent(s.face.into()))?
            .record();
        let mut placed = None;
        for (i, lp) in rec.loops.iter().enumerate() {
            let leaves = |u: &EdgeUse| (u.sense == Sense::Forward) == forward;
            let Some((run, mut rest)) = parted(&lp.uses, s.seam, leaves) else {
                continue;
            };
            let mut after = None;
            for (j, u) in rest.iter().enumerate() {
                let [a, b] = ends_of(draft, u.edge)?;
                if at == if u.sense == Sense::Forward { b } else { a } {
                    after = Some(j + 1);
                }
            }
            let j = after.ok_or_else(|| absent(at.into()))?;
            rest.splice(j..j, run);
            placed = Some((i, rest));
            break;
        }
        let (i, uses) = placed.ok_or_else(|| absent(s.seam.into()))?;
        let rec = draft
            .face_mut(s.face)
            .ok_or_else(|| absent(s.face.into()))?;
        rec.loops
            .get_mut(i)
            .ok_or_else(|| absent(s.face.into()))?
            .uses = uses;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::units::Length;

    use super::*;

    /// The arcs of a body a seam's end cuts from a rim ([`lost`]).
    fn arcs(body: &Brep) -> usize {
        body.edges()
            .filter(|e| lost(body, e.id()).is_some())
            .count()
    }

    fn notched(ball: bool, up: f64) -> Brep {
        let (d, mut cx) = (Document::default(), PlainCx::new());
        let mm = Length::from_mm;
        let at = |o: [f64; 3], z: f64| {
            let o = Point3::new(o[0], o[1], o[2]);
            Frame::new(o, Vec3::new(0.0, 0.0, z), Vec3::X).unwrap()
        };
        let mut cut = |a: &Brep, b: &Brep| {
            boolean(a, b, BooleanOp::Subtract, &mut cx.cx(&d))
                .unwrap()
                .body
        };
        let mut own = PlainCx::new();
        let body = if ball {
            let whole = scx_make::sphere(&at([0.0; 3], up), mm(10.0), &mut own.cx(&d));
            let above = scx_make::cylinder(&at([0.0; 3], 1.0), mm(20.0), mm(20.0), &mut own.cx(&d));
            cut(&whole.unwrap().body, &above.unwrap().body)
        } else {
            let foot = [0.0, 0.0, if up > 0.0 { -20.0 } else { 0.0 }];
            scx_make::cylinder(&at(foot, up), mm(10.0), mm(20.0), &mut own.cx(&d))
                .unwrap()
                .body
        };
        let (sin, cos) = fmath::sin_cos(9.0_f64.to_radians());
        let foot = [10.0 * cos, 10.0 * sin, -5.0];
        let tool = scx_make::cylinder(&at(foot, 1.0), mm(1.2), mm(10.0), &mut own.cx(&d));
        cut(&body, &tool.unwrap().body)
    }

    /// Only a straight seam's end goes on: beside a notch, a cylinder's ruling cuts its rim in
    /// two arcs either of which can go, whichever way its curve runs. A ball's seam is a
    /// circle, whose two ways round both lead to the old end: it is left to the refusal.
    #[test]
    fn a_rim_is_given_up_only_to_a_straight_seam() {
        for up in [1.0, -1.0] {
            assert_eq!(arcs(&notched(false, up)), 2, "cylinder {up}");
            assert_eq!(arcs(&notched(true, up)), 0, "ball {up}");
        }
    }
}
