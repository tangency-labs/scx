// Written for solidcorex. Apache-2.0.
//! A rim that goes all round its faces, in however many arcs.
//!
//! A file may put the rim's vertex beside the wall's seam, or cut the rim into arcs, and a wall
//! read without a seam gets one where another edge of it has its vertex: a lid's, say. The arcs are
//! one rim all the same. No arc's end can stay where it is while another moves, as the wall beside
//! it goes on past both, so a pick of any arc is a pick of the rim.
//!
//! The arcs of one face are joined first ([`Grow::rims_in_one`]), the sheet is grown past the rim
//! in one piece by whatever route takes that ([`super::grow_sheet`]), and the grown rim is cut
//! again at the places nearest the old vertices ([`Joined::cut_again`]). So a rim in arcs has the
//! answer of a rim in one piece, for every kind of wall, and as many edges as before.
//!
//! A side that does not come round, cut into pieces, is no rim: a piece of it alone is refused as
//! before, and pieces picked together are joined where they meet.

use core::f64::consts::TAU;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Face, Refusal, UseGeom, Why};
use scx_curve::CurveError;
use scx_num::budget::{Budget, Stop};
use scx_nurbs_surface::Boundary;

use crate::paid::poles;

use super::{
    BTreeMap, BTreeSet, Curve, EdgeId, EdgeShape, ExtendRefusal, Extended, Extent1d, Extent2d,
    FaceId, Grow, LocalDefect, LocalError, NEAR, Point2, Point3, SQUARE, Surface, VertexId, absent,
    box_side, pcurve_box, round::step, straight_between,
};

/// What the picks of a sheet are once its rims are found.
pub(super) struct Rims {
    /// The picks, with the rest of every rim they hold an arc of.
    picked: BTreeSet<EdgeId>,
    /// The vertices inside a face's side between two edges to be moved as one.
    joints: BTreeSet<VertexId>,
}

/// A sheet with its rims in one piece a face.
pub(super) struct Joined {
    /// The sheet and what became of the given one's edges.
    pub(super) done: Done<Extended>,
    /// The picks in it.
    pub(super) picked: Vec<EdgeId>,
    /// Where a vertex was taken out: the edge that runs over it, and the place.
    cuts: Vec<(EdgeId, Point3)>,
}

/// How an edge goes on from another.
enum GoesOn {
    /// Not as one side.
    No,
    /// On the same face.
    Same,
    /// Across the seam where the face meets itself: it goes round.
    Round,
    /// Across this seam onto the next face, as far as it is smooth.
    Over(EdgeId),
}

impl Grow<'_, '_> {
    /// The rims `picked` holds an arc of: runs of boundary edges of curved faces that come back to
    /// where they start, each edge going on from the one before ([`Grow::goes_on_from`]).
    pub(super) fn rims(&mut self, picked: &BTreeSet<EdgeId>) -> Result<Rims, LocalError> {
        let mut out = Rims {
            picked: picked.clone(),
            joints: BTreeSet::new(),
        };
        // the edges of runs that end somewhere
        let mut open: BTreeSet<EdgeId> = BTreeSet::new();
        let mut round: BTreeSet<EdgeId> = BTreeSet::new();
        for &e in picked {
            self.pay(1)?;
            if round.contains(&e) {
                continue;
            }
            let (arcs, joints) = self.run_from(e, &open)?;
            if let Some(joints) = joints {
                round.extend(&arcs);
                out.picked.extend(arcs);
                out.joints.extend(joints);
                continue;
            }
            // no rim: the pieces picked side by side
            for pair in arcs.windows(2) {
                let &[a, b] = pair else { continue };
                if picked.contains(&a)
                    && picked.contains(&b)
                    && let Some(v) = self.between(a, b)
                    && matches!(self.goes_on_from(a, b, v)?, GoesOn::Same)
                {
                    out.joints.insert(v);
                }
            }
            open.extend(arcs);
        }
        Ok(out)
    }

    /// The vertex edges `a` and `b` share.
    fn between(&self, a: EdgeId, b: EdgeId) -> Option<VertexId> {
        let ends = self.work.body.edge(b)?.ends();
        let mut mine = self.work.body.edge(a)?.ends().into_iter();
        mine.find(|v| ends.contains(v))
    }

    /// The run of edges from `e` on, over each vertex to the one edge there that goes on from the
    /// last, up to one of `open`; and the vertices inside a face's side where it is a rim: it meets
    /// its start again, and every seam it crosses is smooth. The seams are asked last, and only of a
    /// run that comes round. An edge that is the whole of its rim is no run.
    fn run_from(
        &mut self,
        e: EdgeId,
        open: &BTreeSet<EdgeId>,
    ) -> Result<(Vec<EdgeId>, Option<Vec<VertexId>>), LocalError> {
        let body = self.work.body;
        let [start, mut at] = body.edge(e).ok_or_else(|| absent(e.into()))?.ends();
        let mut arcs = vec![e];
        if start == at {
            return Ok((arcs, None));
        }
        let (mut last, mut seams, mut joints) = (e, Vec::new(), Vec::new());
        while at != start {
            let vx = body.vertex(at).ok_or_else(|| absent(at.into()))?;
            let mut next = None;
            for n in vx.edges() {
                self.pay(1)?;
                if n.id() == last || n.fins().len() != 1 {
                    continue;
                }
                let on = match self.goes_on_from(last, n.id(), at)? {
                    GoesOn::No => continue,
                    on => on,
                };
                if next.is_some() {
                    return Ok((arcs, None));
                }
                next = Some((n.id(), n.ends(), on));
            }
            let Some((n, [a, b], on)) = next else {
                return Ok((arcs, None));
            };
            arcs.push(n);
            // a run that comes back to itself, not to its start, would go on for ever
            if open.contains(&n) || a == b || arcs.len() > body.edges().len() {
                return Ok((arcs, None));
            }
            match on {
                GoesOn::Over(s) => seams.push(s),
                GoesOn::Same => joints.push(at),
                GoesOn::Round | GoesOn::No => {}
            }
            last = n;
            at = if a == at { b } else { a };
        }
        // the start is a vertex between two arcs too; it stays where no other does
        match self.goes_on_from(last, e, start)? {
            GoesOn::No => return Ok((arcs, None)),
            GoesOn::Over(s) => seams.push(s),
            GoesOn::Same if joints.len() + 1 < arcs.len() => joints.push(start),
            GoesOn::Same | GoesOn::Round => {}
        }
        for s in seams {
            match self.smooth(s) {
                Ok(true) => {}
                // not smooth, or not a pair of surfaces the proof takes
                Ok(false) | Err(LocalError::Defect(LocalDefect::Tangency(_))) => {
                    return Ok((arcs, None));
                }
                Err(e) => return Err(e),
            }
        }
        Ok((arcs, Some(joints)))
    }

    /// Whether boundary edge `b` goes on from boundary edge `a` past their vertex `at` as one side:
    /// on one face or across one seam, and along one circle of analytic faces, or along the sides of
    /// the boxes of NURBS and procedural ones. A plane's edge does not: there an arc grown alone ends in straight
    /// edges, and is built. Nor does one past a pole: a ball's meridian turns about it, and the one
    /// across from it stays.
    fn goes_on_from(&mut self, a: EdgeId, b: EdgeId, at: VertexId) -> Result<GoesOn, LocalError> {
        let body = self.work.body;
        let read = |e: EdgeId| {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            Ok::<_, LocalError>((edge, edge.fins().next().map(|x| x.face)))
        };
        let ((ea, Some(f)), (eb, Some(g))) = (read(a)?, read(b)?) else {
            return Ok(GoesOn::No);
        };
        let vx = body.vertex(at).ok_or_else(|| absent(at.into()))?;
        if self.on_axis(f, vx.point())? || self.on_axis(g, vx.point())? {
            return Ok(GoesOn::No);
        }
        let one_side = match (self.kind(f)?, self.kind(g)?) {
            (Kind::Analytic, Kind::Analytic) => match (ea.shape(), eb.shape()) {
                (EdgeShape::Curve { curve: ca, .. }, EdgeShape::Curve { curve: cb, .. }) => {
                    one_circle(ca, cb, self.work.tol)
                }
                _ => false,
            },
            (Kind::Net, Kind::Net) => {
                let (sa, sb) = (self.side_of(f, a)?, self.side_of(g, b)?);
                sa.is_some() && sb.is_some() && (f != g || sa == sb)
            }
            _ => false,
        };
        if !one_side {
            return Ok(GoesOn::No);
        }
        let (mut between, mut others) = (Vec::new(), 0);
        for s in vx.edges() {
            self.pay(1)?;
            if s.id() == a || s.id() == b {
                continue;
            }
            others += 1;
            let mut faces = s.fins().map(|x| x.face);
            if s.fins().len() == 2 && faces.all(|x| x == f || x == g) {
                between.push(s.id());
            }
        }
        Ok(match between.as_slice() {
            // the face's own seam ends there, or nothing
            [] if f == g && others == 0 => GoesOn::Same,
            [_] if f == g => GoesOn::Round,
            &[s] => GoesOn::Over(s),
            _ => GoesOn::No,
        })
    }

    /// The side of its surface's box that the use of edge `e` on the NURBS or procedural face `f`
    /// runs along. A procedural one's box is its pcurves', and the use has to run on its side in the
    /// parameters themselves: no net is made to ask how far beside it lies in space.
    pub(super) fn side_of(&mut self, f: FaceId, e: EdgeId) -> Result<Option<Boundary>, LocalError> {
        let fv = self.work.body.face(f).ok_or_else(|| absent(f.into()))?;
        let own_box = match fv.surface() {
            Surface::Procedural(_) => self.own_box(fv)?,
            _ => None,
        };
        for u in fv.uses() {
            self.pay(1)?;
            if u.record().edge != e {
                continue;
            }
            if let UseGeom::Pcurve { curve, .. } = u.geom() {
                self.pay(poles(curve) as u64)?;
            }
            return Ok(match u.geom() {
                UseGeom::Pcurve { curve: c, interval } if straight_between(fv.surface(), c) => {
                    let ends = [c.point(interval.min()), c.point(interval.max())];
                    match (fv.surface(), own_box) {
                        (Surface::Nurbs(n), _) => {
                            box_side(n, n.domain(), ends, NEAR * self.work.tol)
                                .map(|(side, _)| side)
                        }
                        (_, Some(own)) => side_in_uv(own, ends),
                        _ => None,
                    }
                }
                _ => None,
            });
        }
        Ok(None)
    }

    /// The box of the pcurves of face `f` ([`pcurve_box`]), walked once a face.
    fn own_box(&mut self, f: Face<'_>) -> Result<Option<Extent2d>, LocalError> {
        if let Some(&own) = self.boxes.get(&f.id()) {
            return Ok(own);
        }
        self.pay_uses(f)?;
        for u in f.uses() {
            if let UseGeom::Pcurve { curve, .. } = u.geom() {
                self.pay(poles(curve) as u64)?;
            }
        }
        let own = pcurve_box(f);
        self.boxes.insert(f.id(), own);
        Ok(own)
    }

    fn kind(&self, f: FaceId) -> Result<Kind, LocalError> {
        let fv = self.work.body.face(f).ok_or_else(|| absent(f.into()))?;
        Ok(match fv.surface() {
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_) => {
                Kind::Analytic
            }
            Surface::Nurbs(_) | Surface::Procedural(_) => Kind::Net,
            _ => Kind::Other,
        })
    }

    /// Whether `p` lies on the axis the surface of face `f` turns about.
    fn on_axis(&self, f: FaceId, p: Point3) -> Result<bool, LocalError> {
        let fv = self.work.body.face(f).ok_or_else(|| absent(f.into()))?;
        let frame = match fv.surface() {
            Surface::Cylinder(k) => k.frame(),
            Surface::Cone(k) => k.frame(),
            Surface::Sphere(k) => k.frame(),
            Surface::Torus(k) => k.frame(),
            _ => return Ok(false),
        };
        let off = (p - frame.origin()).cross(frame.z().as_vec());
        Ok(off.length() <= self.work.tol)
    }

    /// `units` of work.
    pub(super) fn pay(&mut self, units: u64) -> Result<(), LocalError> {
        step(units, self.work.budget, self.work.stop)
    }

    /// A walk over the uses of face `f`.
    pub(super) fn pay_uses(&mut self, f: Face<'_>) -> Result<(), LocalError> {
        walk(f, self.work.budget, self.work.stop)
    }

    /// The sheet with the edges at each of `rims`' joints joined, or `None` where it has none, or two
    /// edges there do not join (their curves are not one, or the joined edge has no pcurve proved
    /// as near as they are): the sheet is then grown as it stands. A short grant, a stop and a defect
    /// are the call's.
    pub(super) fn rims_in_one(
        &mut self,
        rims: Rims,
        cx: &Cx<'_>,
    ) -> Result<Option<Joined>, LocalError> {
        if rims.joints.is_empty() {
            return Ok(None);
        }
        let body = self.work.body;
        // the copy, and what each join goes through: the edges for those at its vertex, the uses of
        // their faces, and a copy to go back to where it writes pcurves
        let size = size_of(body, self.work.budget, self.work.stop)?;
        self.pay(size)?;
        let mut draft = body.edit();
        // the edge each absorbed one is part of now
        let mut part_of: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
        let mut cuts = Vec::new();
        for v in rims.joints {
            self.pay(size)?;
            let at = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
            // two pieces of one edge keep the pcurves they have; others get new ones
            let mut join = draft.join_edges_at(v, &BTreeSet::new(), cx.doc);
            if matches!(join, Err(Refusal::Left(Why::Uses))) {
                self.pay(size)?;
                join = draft.join_edges_at_fitting(v, cx.doc, self.work.budget, cx.stop);
            }
            match join {
                Ok(join) => {
                    part_of.insert(join.absorbed, join.survivor);
                    cuts.push((join.survivor, at));
                }
                Err(Refusal::Exhausted(e)) => return Err(CurveError::Exhausted(e).into()),
                Err(Refusal::Stopped) => return Err(LocalError::Stopped),
                Err(Refusal::Absent(a)) => return Err(absent(a.entity)),
                Err(Refusal::Left(Why::Pcurves(e))) => return Err(LocalDefect::Pcurves(e).into()),
                Err(_) => return Ok(None),
            }
        }
        // An edge joined has a lower id than the one it took in, so in rising order the edge that
        // one is part of is known already.
        let mut last: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
        for (gone, into) in part_of {
            let into = last.get(&into).copied().unwrap_or(into);
            last.insert(gone, into);
        }
        let now = |e: EdgeId| last.get(&e).copied().unwrap_or(e);
        self.pay(size)?;
        let (sheet, changes) = draft
            .finish(cx.doc)
            .map_err(|u| LocalError::from(LocalDefect::Finish(u.cause)))?;
        let picked: BTreeSet<EdgeId> = rims.picked.into_iter().map(now).collect();
        Ok(Some(Joined {
            done: Done::new(sheet, changes, Report::empty(0)),
            picked: picked.into_iter().collect(),
            cuts: cuts.into_iter().map(|(e, p)| (now(e), p)).collect(),
        }))
    }
}

impl Joined {
    /// `grown`, this sheet grown, with each rim cut at the places nearest its old vertices.
    ///
    /// # Errors
    ///
    /// [`ExtendRefusal::Flips`] where two of them come together, or one and the rim's vertex.
    pub(super) fn cut_again(
        self,
        grown: Done<Extended>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Done<Extended>, LocalError> {
        let mut at: BTreeMap<EdgeId, Vec<f64>> = BTreeMap::new();
        for &(e, p) in &self.cuts {
            let edge = grown.body.edge(e).ok_or_else(|| absent(e.into()))?;
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return Err(ExtendRefusal::Flips(e).into());
            };
            step(1, budget, cx.stop)?;
            let found = curve.invert_within(p, Some(interval), budget, cx.stop)?;
            let mut t = found.foot().at;
            // a closed curve's foot may be told a turn away
            if matches!(curve, Curve::Circle(_) | Curve::Ellipse(_)) {
                t += TAU * ((interval.min() - t) / TAU).ceil();
            }
            at.entry(e).or_default().push(t);
        }
        let zone = cx.doc.resolution().zone().mm();
        // the copy, and the check of it once it is cut
        let size = size_of(&grown.body, budget, cx.stop)?;
        step(2 * (size + self.cuts.len() as u64), budget, cx.stop)?;
        let mut draft = grown.body.edit();
        for (e, mut ts) in at {
            let edge = grown.body.edge(e).ok_or_else(|| absent(e.into()))?;
            if let EdgeShape::Curve { curve, interval } = edge.shape() {
                ts.sort_by(f64::total_cmp);
                let mut before = interval.min();
                for &t in ts.iter().chain([&interval.max()]) {
                    let mid = curve.point(0.5 * (before + t));
                    let apart = curve.point(before).distance(mid) + mid.distance(curve.point(t));
                    if t <= before || apart <= zone {
                        return Err(ExtendRefusal::Flips(e).into());
                    }
                    before = t;
                }
            }
            for fin in edge.fins() {
                let face = grown.body.face(fin.face);
                walk(
                    face.ok_or_else(|| absent(fin.face.into()))?,
                    budget,
                    cx.stop,
                )?;
            }
            draft
                .split_edge_at(e, &ts)
                .map_err(|_| ExtendRefusal::Flips(e))?;
        }
        let (body, changes) = draft
            .finish(cx.doc)
            .map_err(|u| LocalError::from(LocalDefect::Finish(u.cause)))?;
        let cut = Done::new(body, changes, Report::empty(0));
        Ok(self.done.then(grown).then(cut))
    }
}

/// What a copy of `body` and a check of it go through: every id, whether anything has it still or
/// not, and every use. Counting them is paid here.
fn size_of(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<u64, LocalError> {
    let slots = crate::part::slots(body) as u64;
    step(slots, budget, stop)?;
    let uses: usize = body.edges().map(|e| e.fins().len()).sum();
    Ok(slots + uses as u64)
}

/// A walk over the loops and uses of `f`, paid loop by loop.
fn walk(f: Face<'_>, budget: &mut Budget, stop: &Stop) -> Result<(), LocalError> {
    for l in f.loops() {
        step(1 + l.len() as u64, budget, stop)?;
    }
    Ok(())
}

/// How a face's rim is read.
enum Kind {
    /// By its circles.
    Analytic,
    /// By the sides of its box: NURBS and procedural surfaces.
    Net,
    /// Not at all.
    Other,
}

/// Whether `a` and `b` are one circle, whichever way each runs and wherever it starts.
fn one_circle(a: &Curve, b: &Curve, tol: f64) -> bool {
    let (Curve::Circle(a), Curve::Circle(b)) = (a, b) else {
        return false;
    };
    let (fa, fb) = (a.frame(), b.frame());
    fa.origin().distance(fb.origin()) <= tol
        && (a.radius().mm() - b.radius().mm()).abs() <= tol
        && fa.z().as_vec().cross(fb.z().as_vec()).length() <= SQUARE
}

/// The side of box `own` that a straight pcurve between `ends` runs on, to rounding.
fn side_in_uv(own: Extent2d, ends: [Point2; 2]) -> Option<Boundary> {
    let (u, v) = (own.x_interval(), own.y_interval());
    let on = |at: f64, range: Extent1d, got: [f64; 2]| {
        got.iter()
            .all(|x| (x - at).abs() <= 1e-12 * (range.max() - range.min()))
    };
    let (us, vs) = (ends.map(|p| p.x), ends.map(|p| p.y));
    Boundary::ALL.into_iter().find(|side| match side {
        Boundary::UMin => on(u.min(), u, us),
        Boundary::UMax => on(u.max(), u, us),
        Boundary::VMin => on(v.min(), v, vs),
        Boundary::VMax => on(v.max(), v, vs),
    })
}

#[cfg(test)]
mod tests;
