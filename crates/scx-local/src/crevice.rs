// Written for solidcorex. Apache-2.0.
//! A union's closed crevice between two touching cylinders, opened again where a replacement
//! parts them (PF3101).
//!
//! A union closes the crevice beside two cylinders on parallel axes that touch along a line
//! within the zone, side by side or one in the other's bore (PF2995, Brett's Q4-A): the two
//! faces meet along two mouth lines on the smaller, where the other stands the zone off, and
//! the sliver between them is filled. The union does not look ahead: a later move of one of
//! the faces, meant to part the cylinders, finds two lines whose faces no longer meet. Parting
//! the closed crevice is the replacement's job (12-12 ruling).
//!
//! Where a face the replacement moves is one side of such a crevice, and the move changes how
//! the two surfaces stand to each other (a face of the pair moved alone, or both moved apart),
//! the crevice is opened up front into the touch the union closed: the two mouth lines become
//! one edge on the touch line, the line between the two feet the surfaces have nearest each
//! other (each within half the gap, at most half the zone, of it), with four fins in radial
//! order, and each pair of the lines' ends one vertex on it. The arcs that ended there run on
//! to it (a whole circle where both its ends were). That is the body of two cylinders touching
//! along an edge of four fins (`BO31b`), which the parting ([`crate::part`]) then takes apart as
//! it does any touch. Decided from the geometry before the replacement runs, not after a
//! refusal; a face pair moved together, rigidly, keeps its closed crevice, its mouth lines
//! carried and proved afresh against the moved walls (`kept_record` in [`crate::replace`]).
//!
//! Only the closed crevice the union builds is read: two line edges between the same two
//! cylinders (each side one face, or two where a later touch cut it: the middle of three
//! pins), every other edge at their ends an arc of a plane section of its cylinder (a circle
//! square to the axes, or an ellipse where the end is cut across them), through the new
//! vertex, where the touch line meets that plane, within the zone; or a section of its
//! cylinder by a cylinder across the pins (an end cut by a bore, linejoin review 3), the new
//! vertex where the touch line meets that cylinder, each section run on to it as its own end
//! piece continued and proved afresh off both its faces (a certified record under the zone
//! times the accuracy ratio, as a kept record's). Any other shape is left as
//! it is (each crevice on its own: those opened before it stay open), and the replacement
//! answers as before. Where the pins' ends lie in one plane, an arc between the two lines' ends
//! parts the two ends' faces (#3608); it closes to nothing with the crevice, and goes. Side by side, the four fins alternate in how they bend off the line;
//! a rod in a bore has both faces bend the same way at each way out, and the one bending more
//! lies farther ([`Crevice::order_fins`]). A rod's end in the bore's mouth, joined to the
//! plate's face across the crevice, is a face of its own again ([`split_lobes`]). A face whose other edge has no
//! exact pcurve (another crevice's mouth line within the zone of its surface) takes fitted
//! pcurves, each proved with no raise.
//!
//! The body's [`Removed`](scx_brep::op::Removed) record of the closed crevice is carried as
//! it was (its bound still holds: the opened body is the exact one).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::record::{EdgeShape, FaceRecord, Fin, LoopRecord, UseGeom};
use scx_brep::{
    Brep, Changes, Draft, EdgeId, Face, FaceId, Origin, PcurveWriteError, UvSide, VertexId,
};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::cert::{Basis, Cert, Claim, Method, Proofs, Reads, Recorded};
use scx_num::consts::MAX_ACCURACY_RATIO;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::tol::within_coincidence_tol;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Surface, curve_surface_gap};

use crate::error::LocalError;
use crate::part::{slots, stored, stored_uv, touching_edges};
use crate::replace::record_aim;
use crate::runs_on::Meter;

/// A body with closed crevices opened, or with faces in lobes parted ([`lobes_at`]).
pub(crate) struct Opened {
    /// The body, its points as they were but on the touch lines.
    pub(crate) body: Brep,
    /// How it came from the one it was made of.
    pub(crate) changes: Changes,
    /// Each face made by [`split_lobes`], after the face it was a piece of till then, in the order
    /// they were made. Both lie on the one surface, so what is asked of the first is asked of both.
    pub(crate) pieces: Vec<(FaceId, FaceId)>,
}

/// `body` with every closed crevice beside a replaced face that the replacement parts opened
/// into its touch (module docs); `None` where there is none.
pub(crate) fn reopen(
    body: &Brep,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Opened>, Halted> {
    let new: BTreeMap<FaceId, &Surface> = with.iter().map(|(f, s)| (*f, s)).collect();
    let res = body.resolution();
    let mut out: Option<Opened> = None;
    // A crevice whose ends are not the shape read here stays closed; those opened before it
    // stay open.
    let mut closed: BTreeSet<EdgeId> = BTreeSet::new();
    loop {
        let now = out.as_ref().map_or(body, |o| &o.body);
        let Some(c) = replaced
            .iter()
            .find_map(|&f| crevice_on(now, f, &new, res, &closed))
        else {
            return Ok(out);
        };
        let mut draft = now.edit();
        // a face that does not part keeps the crevice closed; a halt ends the whole reading
        let mut halt = Ok(());
        let opened = c.open(now, &mut draft, cx, &mut || {
            halt = cx.stop.check().map_err(Halted::from);
            if halt.is_ok() {
                halt = budget.charge(1).map_err(Halted::from);
            }
            halt.is_ok().then_some(())
        });
        halt?;
        let parted = match opened {
            Some(faces) => c.part(&mut draft, &faces, budget, cx.stop)?,
            None => None,
        };
        let finished = parted.and_then(|p| Some((draft.finish(cx.doc).ok()?, p)));
        let Some(((made, changes), parted)) = finished else {
            closed.insert(c.keep);
            continue;
        };
        out = Some(match out {
            None => Opened {
                body: made,
                changes,
                pieces: parted,
            },
            Some(before) => {
                let changes = before.changes.then(changes, &made, |o| o);
                let mut pieces = before.pieces;
                pieces.extend(parted);
                Opened {
                    body: made,
                    changes,
                    pieces,
                }
            }
        });
    }
}

/// A closed crevice to open: its two faces, the mouth line kept (on the touch line after) and
/// the one merged into it, whether that one runs against the kept one, the touch line, and
/// each end of the kept line with the end of the other merged into it.
struct Crevice {
    faces: Vec<FaceId>,
    keep: EdgeId,
    gone: EdgeId,
    flip: bool,
    touch: Line,
    ends: [(VertexId, VertexId); 2],
}

/// The cylinder of a face's surface.
fn cylinder(s: &Surface) -> Option<&Cylinder> {
    match s {
        Surface::Cylinder(k) => Some(k),
        _ => None,
    }
}

/// The line an edge runs on and its interval.
fn line_of(body: &Brep, e: EdgeId) -> Option<(Line, Extent1d)> {
    match body.edge(e)?.shape() {
        EdgeShape::Curve {
            curve: Curve::Line(l),
            interval,
        } => Some((*l, *interval)),
        _ => None,
    }
}

/// How two cylinders on parallel axes touch: the feet of the touch on `a` and on `b`, and the
/// gap between the surfaces there (negative where they overlap). `None` where the axes are not parallel within
/// `zone` over `reach` or the axes coincide.
fn touch_of(a: &Cylinder, b: &Cylinder, zone: f64, reach: f64) -> Option<(Point3, Point3, f64)> {
    let z = a.frame().z().as_vec();
    let zb = b.frame().z().as_vec();
    if z.cross(zb).length() * reach > zone {
        return None;
    }
    let (oa, ob) = (a.frame().origin(), b.frame().origin());
    let w = ob - oa;
    let w = w - z * w.dot(z);
    let dist = w.length();
    if dist.is_nan() || dist <= 0.0 {
        return None;
    }
    let u = w * (1.0 / dist);
    let (ra, rb) = (a.radius().mm(), b.radius().mm());
    // Side by side, `b` in `a`'s bore, `a` in `b`'s: the gap each way; the one within the
    // zone is the touch.
    let ob = ob - z * (ob - oa).dot(z);
    let side = (oa + u * ra, ob - u * rb, dist - (ra + rb));
    let b_in_a = (oa + u * ra, ob + u * rb, (ra - rb) - dist);
    let a_in_b = (oa - u * ra, ob - u * rb, (rb - ra) - dist);
    [side, b_in_a, a_in_b]
        .into_iter()
        .find(|(_, _, gap)| gap.abs() <= zone)
}

/// The closed crevice on face `f` that the replacement by `new` parts, if any (module docs).
fn crevice_on(
    body: &Brep,
    f: FaceId,
    new: &BTreeMap<FaceId, &Surface>,
    res: Resolution,
    closed: &BTreeSet<EdgeId>,
) -> Option<Crevice> {
    let zone = res.zone().mm();
    let face = body.face(f)?;
    let kf = cylinder(face.surface())?;
    // The line edges between `f`'s cylinder and one other, by the other: found on `f` and on
    // the faces across it (either side may be cut at the touch into two faces, the middle of
    // three pins), each edge between a face of each.
    let surface = |g: FaceId| body.face(g).and_then(|x| cylinder(x.surface()).copied());
    let mut lines: Vec<(Cylinder, Vec<(EdgeId, FaceId)>)> = Vec::new();
    // Both fins of a mouth line must belong to cylinders. In particular
    // a plane capping many cylinders contributes no line, so do not
    // walk all its loops once for each cylinder.
    let mut across = Vec::new();
    for u in face.uses() {
        let e = u.edge();
        for g in e.fins().map(|x| x.face) {
            if g != f && cylinder(body.face(g)?.surface()).is_some() && !across.contains(&g) {
                across.push(g);
            }
        }
    }
    for h in core::iter::once(f).chain(across) {
        for u in body.face(h)?.uses() {
            let e = u.edge();
            let [a, b] = &e.adjacency().fins[..] else {
                continue;
            };
            let (p, q) = (a.face, b.face);
            if p == q || line_of(body, e.id()).is_none() {
                continue;
            }
            let (Some(kp), Some(kq)) = (surface(p), surface(q)) else {
                continue;
            };
            let (g, kg) = match (kp == *kf, kq == *kf) {
                (true, false) => (q, kq),
                (false, true) => (p, kp),
                _ => continue,
            };
            match lines.iter_mut().find(|(k, _)| *k == kg) {
                Some((_, list)) => {
                    if !list.iter().any(|(x, _)| *x == e.id()) {
                        list.push((e.id(), g));
                    }
                }
                None => lines.push((kg, vec![(e.id(), g)])),
            }
        }
    }
    for (kg, edges) in lines {
        let [(e1, g1), (e2, _)] = edges[..] else {
            continue;
        };
        let (l1, i1) = line_of(body, e1)?;
        let (l2, i2) = line_of(body, e2)?;
        let reach =
            (l1.direction().length() * i1.length()).max(l2.direction().length() * i2.length());
        let Some((fa, fb, gap)) = touch_of(kf, &kg, zone, reach) else {
            continue;
        };
        let size = mag(kf.frame().origin()).max(mag(kg.frame().origin()))
            + kf.radius().mm()
            + kg.radius().mm();
        // Each side's faces' new surface (none where it stays), as `f`'s: faces of one side
        // moved apart from each other part the touch anyway.
        let side = |g: FaceId| {
            let own = new.get(&g).copied();
            body.edge(e1)
                .into_iter()
                .chain(body.edge(e2))
                .flat_map(|e| e.fins().map(|x| x.face).collect::<Vec<_>>())
                .filter(|&h| surface(h) == surface(g))
                .all(|h| new.get(&h).copied() == own)
                .then_some(own)
        };
        let moved = match (side(f), side(g1)) {
            (Some(a), Some(b)) => parts(kf, &kg, [a, b], gap, res, [reach, size]),
            _ => true,
        };
        if !moved {
            continue;
        }
        let mut faces: Vec<FaceId> = Vec::new();
        for e in [e1, e2] {
            for x in body.edge(e)?.fins() {
                if !faces.contains(&x.face) {
                    faces.push(x.face);
                }
            }
        }
        let (keep, gone) = (e1.min(e2), e1.max(e2));
        if closed.contains(&keep) {
            continue;
        }
        let (lk, _) = line_of(body, keep)?;
        let (lg, _) = line_of(body, gone)?;
        let flip = lk.direction().dot(lg.direction()) < 0.0;
        // The touch line: through the middle of the feet, along the kept line.
        let z = kf.frame().z().as_vec();
        let fb = fb - z * (fb - fa).dot(z);
        let mid = fa + (fb - fa) * 0.5;
        let d = z * lk.direction().dot(z);
        let o = mid + d * ((lk.origin() - mid).dot(d) / d.dot(d));
        let touch = Line::new(o, d).ok()?;
        let ek = body.edge(keep)?.geometry().ends;
        let eg = body.edge(gone)?.geometry().ends;
        let eg = if flip { [eg[1], eg[0]] } else { eg };
        if ek[0] == ek[1] || eg[0] == eg[1] || ek.iter().any(|v| eg.contains(v)) {
            continue;
        }
        return Some(Crevice {
            faces,
            keep,
            gone,
            flip,
            touch,
            ends: [(ek[0], eg[0]), (ek[1], eg[1])],
        });
    }
    None
}

/// Whether the replacement parts the touch of `a` and `b` (gap `gap`): one of them moved
/// alone, or both to cylinders that no longer stand as they did (another gap, or another
/// shape). A pair moved together keeps its touch, and the crevice stays closed.
fn parts(
    a: &Cylinder,
    b: &Cylinder,
    now: [Option<&Surface>; 2],
    gap: f64,
    res: Resolution,
    [reach, size]: [f64; 2],
) -> bool {
    let (na, nb) = match (now[0], now[1]) {
        (None, None) => return false,
        (Some(s), None) => (s, &Surface::Cylinder(*b)),
        (None, Some(s)) => (&Surface::Cylinder(*a), s),
        (Some(x), Some(y)) => (x, y),
    };
    let (Some(ka), Some(kb)) = (cylinder(na), cylinder(nb)) else {
        return true;
    };
    if na == &Surface::Cylinder(*a) && nb == &Surface::Cylinder(*b) {
        return false;
    }
    let same_radii = ka.radius() == a.radius() && kb.radius() == b.radius();
    // Moved together: the same radii, and the gap the same within the coincidence reach (a
    // rigid map's rounding).
    match touch_of(ka, kb, res.zone().mm(), reach) {
        Some((_, _, now)) => {
            !(same_radii
                && within_coincidence_tol(
                    res,
                    (now - gap).abs(),
                    Accuracy::ZERO,
                    Accuracy::ZERO,
                    size,
                ))
        }
        None => true,
    }
}

impl Crevice {
    /// Writes the opened touch into `draft` (module docs). `None` where the crevice's ends are
    /// not the shape read here; the draft is then dropped.
    fn open(
        &self,
        body: &Brep,
        draft: &mut Draft,
        cx: &Cx<'_>,
        look: &mut impl FnMut() -> Option<()>,
    ) -> Option<BTreeSet<FaceId>> {
        let d = self.touch.direction();
        let o = self.touch.origin();
        let dd = d.dot(d);
        let param = |p: Point3| (p - o).dot(d) / dd;
        let zone = body.resolution().zone().mm();
        // Each merged end on the touch line, where it meets the plane of the end's arcs (square
        // to the axes, or slanted: an end cut across the pins).
        let mut at: BTreeMap<VertexId, (VertexId, Point3)> = BTreeMap::new();
        for &(k, g) in &self.ends {
            let q = self.end_on_touch(body, [k, g])?;
            at.insert(k, (k, q));
            at.insert(g, (k, q));
        }
        // Every other edge at those ends: an arc of a plane section of its cylinder (a circle,
        // or an ellipse on a slanted end), or a NURBS section (an end cut by a cylinder),
        // through the new end within the zone; its interval runs on to it.
        let mut arcs: BTreeMap<EdgeId, (Curve, Extent1d, [VertexId; 2])> = BTreeMap::new();
        let mut shut: BTreeSet<EdgeId> = BTreeSet::new();
        for &v in at.keys() {
            for e in body.vertex(v)?.edges() {
                let id = e.id();
                if [self.keep, self.gone].contains(&id)
                    || arcs.contains_key(&id)
                    || shut.contains(&id)
                {
                    continue;
                }
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return None;
                };
                let ends = e.geometry().ends;
                // a cut from the one line to the other (#3608)
                let straight = matches!(curve, Curve::Line(_));
                if straight && ends.iter().all(|v| at.contains_key(v)) {
                    look()?;
                    shut.insert(id);
                    continue;
                }
                let mut t = [interval.min(), interval.max()];
                let mut to = ends;
                for ((t, to), end) in t.iter_mut().zip(to.iter_mut()).zip(ends) {
                    let Some(&(w, q)) = at.get(&end) else {
                        continue;
                    };
                    let th = if let Curve::Nurbs(_) = curve {
                        run_on(curve, *t, q)?
                    } else {
                        let th = angle_on(curve, q)?;
                        let tau = core::f64::consts::TAU;
                        th + tau * ((*t - th) / tau).round()
                    };
                    *t = th;
                    *to = w;
                }
                let conic = !matches!(curve, Curve::Nurbs(_));
                // An arc between the two ends of one touch closes to nothing: it ends the
                // crevice, between the tops of two pins in one plane (#3608) or a top and a wall.
                if conic && to[0] == to[1] && t[1] - t[0] < core::f64::consts::PI {
                    look()?;
                    shut.insert(id);
                    continue;
                }
                let span = Extent1d::new(t[0], t[1])?;
                // A section run on past its end (the end cut by a cylinder): the same
                // curve, its end piece continued as its own polynomial.
                let curve = match curve {
                    Curve::Nurbs(n) => Curve::Nurbs(Arc::new(n.extended(span).ok()?)),
                    c => c.clone(),
                };
                for (&th, end) in t.iter().zip(ends) {
                    if let Some(&(_, q)) = at.get(&end)
                        && curve.point(th).distance(q) > zone
                    {
                        return None;
                    }
                }
                arcs.insert(id, (curve, span, to));
            }
        }
        let mut faces: BTreeSet<FaceId> = self.faces.iter().copied().collect();
        for &e in &shut {
            for f in body.edge(e)?.fins().map(|x| x.face) {
                for _ in body.face(f)?.uses() {
                    look()?;
                }
                draft.edit_face(f, |rec| {
                    for lp in &mut rec.loops {
                        lp.uses.retain(|u| u.edge != e);
                    }
                })?;
                faces.insert(f);
            }
            draft.remove_edge(e)?;
        }
        // The faces' uses of the merged line move onto the kept one.
        for &f in &self.faces {
            draft.edit_face(f, |rec| {
                for lp in &mut rec.loops {
                    for u in &mut lp.uses {
                        if u.edge == self.gone {
                            u.edge = self.keep;
                            if self.flip {
                                u.sense = u.sense.reversed();
                            }
                        }
                    }
                }
            })?;
        }
        draft.merge_edge(self.gone, self.keep)?;
        for (&e, (c, interval, ends)) in &arcs {
            // A section run on past its end is proved afresh off its faces' surfaces.
            let record = match c {
                Curve::Nurbs(_) => Some(run_on_record(body, e, c, *interval, cx)?),
                _ => None,
            };
            let g = draft.edge_mut(e)?;
            g.shape = EdgeShape::Curve {
                curve: c.clone(),
                interval: *interval,
            };
            g.ends = *ends;
            if let Some(r) = record {
                scx_brep::op::rewrite(&mut g.accuracy, Some(r));
            }
        }
        let ends = [self.ends[0].0, self.ends[1].0];
        let span = Extent1d::new(param(at.get(&ends[0])?.1), param(at.get(&ends[1])?.1))?;
        {
            let g = draft.edge_mut(self.keep)?;
            g.shape = EdgeShape::Curve {
                curve: Curve::Line(self.touch),
                interval: span,
            };
        }
        for &(k, g) in &self.ends {
            let q = at.get(&k)?.1;
            draft.vertex_mut(k)?.point = q;
            (draft.merge_vertices(&[g], k, &mut || look().ok_or(())).ok())??;
        }
        self.order_fins(body, draft, span)?;
        for e in arcs.keys() {
            faces.extend(body.edge(*e)?.fins().map(|x| x.face));
        }
        for &f in &faces {
            // A face whose other edge has no exact pcurve (the next crevice's mouth line on
            // the middle of three pins, within the zone of it) takes the fitting writer, every
            // fitted use proved with no raise, as the join's does.
            match draft.write_pcurves(f, cx.doc) {
                Ok(()) => {}
                Err(PcurveWriteError::NeedsFit { .. }) => {
                    let mut budget = cx.budget();
                    let fitted = draft
                        .write_pcurves_fitting(f, cx.doc, Proofs::Prove, &mut budget, cx.stop)
                        .ok()?;
                    if !fitted.iter().all(|u| u.proved && u.raise.is_none()) {
                        return None;
                    }
                }
                Err(_) => return None,
            }
        }
        faces.retain(|f| !self.faces.contains(f));
        Some(faces)
    }

    /// The `faces` round the opened crevice parted at its ends ([`split_lobes`]), and the faces made,
    /// each after the one it is of. `None` where the draft does not take a split.
    fn part(
        &self,
        draft: &mut Draft,
        faces: &BTreeSet<FaceId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<(FaceId, FaceId)>>, Halted> {
        let ends: BTreeSet<VertexId> = self.ends.iter().map(|&(k, _)| k).collect();
        split_all(draft, faces.iter().map(|&f| (f, &ends)), budget, stop)
    }

    /// Where the touch line meets the plane of the arcs at one end of the crevice (`ends`: the
    /// kept line's end and the merged one's), the plane of the first conic edge there other
    /// than the two lines; where that edge is another section, where the touch line meets
    /// the cylinder of the face across it from the crevice's ([`Self::meets`]). `None` for
    /// any other wall, or where the point is not finite (the touch line along the plane).
    fn end_on_touch(&self, body: &Brep, ends: [VertexId; 2]) -> Option<Point3> {
        for v in ends {
            for e in body.vertex(v)?.edges() {
                if e.id() == self.keep || e.id() == self.gone {
                    continue;
                }
                let frame = match e.shape() {
                    EdgeShape::Curve {
                        curve: Curve::Circle(c),
                        ..
                    } => *c.frame(),
                    EdgeShape::Curve {
                        curve: Curve::Ellipse(c),
                        ..
                    } => *c.frame(),
                    // Another section (the end cut by a cylinder across the pins): where
                    // the touch line meets the wall the end lies on, the face across the
                    // edge from the crevice's.
                    EdgeShape::Curve { .. } => {
                        let wall = e.fins().map(|x| x.face).find(|g| !self.faces.contains(g))?;
                        let near = body.vertex(v)?.point();
                        return self.meets(body.face(wall)?.surface(), near);
                    }
                    EdgeShape::Collapsed => return None,
                };
                let n = frame.z().as_vec();
                let (o, d) = (self.touch.origin(), self.touch.direction());
                let t = (frame.origin() - o).dot(n) / d.dot(n);
                return t.is_finite().then(|| self.touch.point(t));
            }
        }
        None
    }

    /// Where the touch line meets the cylinder `s` nearest `near` (the closed form: the
    /// line's distance from the axis is the radius at two parameters at most). `None` for
    /// any other surface, or where the line misses it.
    fn meets(&self, s: &Surface, near: Point3) -> Option<Point3> {
        let k = cylinder(s)?;
        let z = k.frame().z().as_vec();
        let (o, d) = (self.touch.origin(), self.touch.direction());
        let w = o - k.frame().origin();
        let (w, d) = (w - z * w.dot(z), d - z * d.dot(z));
        let r = k.radius().mm();
        // |w + t d|^2 = r^2: a t^2 + 2 b t + c = 0.
        let (a, b, c) = (d.dot(d), w.dot(d), (w.length() - r) * (w.length() + r));
        let disc = b * b - a * c;
        if !(a > 0.0 && disc >= 0.0) {
            return None;
        }
        let root = disc.sqrt();
        // The root of larger magnitude without cancellation, the other from the product.
        let q = -(b + root.copysign(b));
        let ts = [q / a, c / q];
        ts.into_iter()
            .filter(|t| t.is_finite())
            .map(|t| self.touch.point(t))
            .min_by(|p, q| p.distance(near).total_cmp(&q.distance(near)))
    }

    /// Puts the kept line's four fins in radial order about its direction (counter-clockwise,
    /// the right-hand rule). Each face leaves the line along the tangent plane both share
    /// there, one way or the other (`n x t` for a use of direction `t` on a face of natural
    /// normal `n`, the face on the use's left seen from the front), and bends off it towards
    /// its axis: so at each way out, the face bending clockwise comes first. Where both bend
    /// the same way (a rod in a bore), their sections square to the line are circles tangent
    /// to the way out at the line, `s k x^2 / 2` off it at `x` along it to second order (`k`
    /// the curvature `1/r`, `s` the bend's sign), so the angles about the line order as the
    /// signed curvatures `s k`: the face bending more lies farther the way it bends. Equal
    /// signed curvatures (one cylinder twice) have no order: `None`.
    fn order_fins(&self, body: &Brep, draft: &mut Draft, span: Extent1d) -> Option<()> {
        let t = self.touch.direction();
        let at = self.touch.point(span.mid());
        let mut keyed: Vec<((u8, f64), Fin)> = Vec::new();
        let fins: Vec<Fin> = draft.edge(self.keep)?.fins().collect();
        let mut way: Option<Vec3> = None;
        for fin in fins {
            let k = cylinder(body.face(fin.face)?.surface())?;
            let z = k.frame().z().as_vec();
            let r = at - k.frame().origin();
            let r = r - z * r.dot(z);
            let r = r * (1.0 / r.length());
            let n = match k.sense() {
                Sense::Forward => r,
                Sense::Reversed => -r,
            };
            let tu = match fin.sense {
                Sense::Forward => t,
                Sense::Reversed => -t,
            };
            let dir = n.cross(tu);
            let b = *way.get_or_insert(dir);
            let base = u8::from(dir.dot(b) <= 0.0);
            let ccw = (-r).dot(t.cross(dir)) > 0.0;
            let bend = if ccw { 1.0 } else { -1.0 } / k.radius().mm();
            keyed.push((
                (
                    match (base, ccw) {
                        (0, true) => 0,
                        (1, false) => 1,
                        (1, true) => 2,
                        _ => 3,
                    },
                    bend,
                ),
                fin,
            ));
        }
        keyed.sort_by(|(a, _), (b, _)| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
        if keyed
            .iter()
            .zip(keyed.iter().skip(1))
            .any(|(a, b)| a.0 == b.0)
        {
            return None;
        }
        let adj = draft.adjacency_mut(self.keep)?;
        adj.fins = keyed.into_iter().map(|(_, f)| f).collect();
        Some(())
    }
}

/// Each of `faces` parted at each of the vertices beside it ([`split_lobes`]), and the faces made, each
/// after the one it is of. `None` where the draft does not take a split.
///
/// perf: a face is walked once for each of its vertices, and so is each piece made of it: n bosses in a
/// row whose tops are one face take n x n.
fn split_all<'a>(
    draft: &mut Draft,
    faces: impl IntoIterator<Item = (FaceId, &'a BTreeSet<VertexId>)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<(FaceId, FaceId)>>, Halted> {
    let mut pieces: Vec<(FaceId, FaceId)> = Vec::new();
    for (f, at) in faces {
        // a piece made at one vertex may be in lobes at the next
        let mut left = vec![f];
        while let Some(f) = left.pop() {
            for &v in at {
                match split_lobes(draft, f, v, budget, stop)? {
                    None => return Ok(None),
                    Some(None) => {}
                    Some(Some(made)) => {
                        pieces.push((f, made));
                        left.push(made);
                    }
                }
            }
        }
    }
    Ok(Some(pieces))
}

/// How many fins or ids are read between two payments ([`any_moved`], [`each_face`]).
const BLOCK: usize = 256;

/// Whether one of `fins` is of a face of `moved`: each block of them paid for before it is read, those
/// that hold none too.
fn any_moved(
    fins: &[Fin],
    moved: &BTreeMap<FaceId, Surface>,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    for some in fins.chunks(BLOCK) {
        meter.spend(some.len())?;
        if some.iter().any(|x| moved.contains_key(&x.face)) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// `read` on every face of `body`, each block of the ids ever given to one paid for before it is looked
/// up, those of faces that are gone too.
fn each_face<'b>(
    body: &'b Brep,
    meter: &mut Meter<'_>,
    mut read: impl FnMut(Face<'b>, &mut Meter<'_>) -> Result<(), LocalError>,
) -> Result<(), LocalError> {
    let slots = body.face_slots();
    for from in (0..slots).step_by(BLOCK) {
        let to = slots.min(from + BLOCK);
        meter.spend(to - from)?;
        for i in from..to {
            let face = u32::try_from(i).ok().map(FaceId::from_raw);
            if let Some(f) = face.and_then(|f| body.face(f)) {
                read(f, meter)?;
            }
        }
    }
    Ok(())
}

/// The faces of `body` with a loop that passes an end of one of the edges `touching` twice, each with
/// those ends, of the edges along which a face of `moved` touches another.
fn passed_twice(
    body: &Brep,
    touching: &[EdgeId],
    moved: &BTreeMap<FaceId, Surface>,
    meter: &mut Meter<'_>,
) -> Result<BTreeMap<FaceId, BTreeSet<VertexId>>, LocalError> {
    let mut at: BTreeSet<VertexId> = BTreeSet::new();
    for e in touching.iter().filter_map(|&e| body.edge(e)) {
        if any_moved(&e.adjacency().fins, moved, meter)? {
            at.extend(e.ends());
        }
    }
    let mut twice: BTreeMap<FaceId, BTreeSet<VertexId>> = BTreeMap::new();
    if at.is_empty() {
        return Ok(twice);
    }
    each_face(body, meter, |f, meter| {
        for l in f.loops() {
            meter.spend(1)?;
            let mut seen = BTreeSet::new();
            for u in l.uses() {
                meter.spend(1)?;
                let v = u.start().id();
                if at.contains(&v) && !seen.insert(v) {
                    twice.entry(f.id()).or_default().insert(v);
                }
            }
        }
        Ok(())
    })?;
    Ok(twice)
}

/// `body` with every face in its pieces ([`split_lobes`]) that is in lobes at an end of an edge along
/// which a face of `moved` touches another; `None` where no face is. The tops of two bosses that touch
/// along an upright line, written as one face: where the walls part, that face would have two outer
/// loops.
///
/// perf: the body's edge ids are gone through once, with the fins where an edge touches; where a moved
/// face touches, the face ids and the uses too, and again for the check of a copy that is made. All of it
/// is paid before it is read, whether or not a face is found.
pub(crate) fn lobes_at(
    body: &Brep,
    moved: &BTreeMap<FaceId, Surface>,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Opened>, LocalError> {
    let touching = touching_edges(body, budget, cx.stop)?;
    let meter = &mut Meter::new(budget, cx.stop);
    let twice = passed_twice(body, &touching, moved, meter)?;
    if twice.is_empty() {
        return Ok(None);
    }
    meter.spend(slots(body))?;
    let mut draft = body.edit();
    let faces = twice.iter().map(|(&f, at)| (f, at));
    let pieces = split_all(&mut draft, faces, budget, cx.stop)?;
    let Some(pieces) = pieces.filter(|p| !p.is_empty()) else {
        return Ok(None);
    };
    let meter = &mut Meter::new(budget, cx.stop);
    // a split adds a face, no edge and no vertex
    meter.spend(slots(body) + pieces.len())?;
    // the copy is checked round every face of a shell that changed, as in [`crate::part`]
    each_face(body, meter, |f, meter| {
        for u in f.uses() {
            meter.spend(stored_uv(u.geom()) + stored(u.edge().shape()))?;
        }
        Ok(())
    })?;
    Ok(draft.finish(cx.doc).ok().map(|(body, changes)| Opened {
        body,
        changes,
        pieces,
    }))
}

/// Where `face` (other than the crevice's own) has a loop that passes `v` (the opened end)
/// twice, in two lobes, each read as bounding a region from outside or as a hole (proved,
/// [`LoopRecord::is_outer`]), the lobes that bound regions of their own become faces, as the
/// two touching faces were before the union joined them across the crevice:
/// - both lobes outer (two cylinders' caps on one plane; a plate's top whose two sides a round
///   boss's foot touches): the face is two, one for each lobe;
/// - one lobe outer and one a hole, beside the face's own outer loop (a rod's end in the mouth of
///   the bore it stands in): the outer lobe is a face of its own, and the hole stays in the face.
///
/// The face's other loops go with the lobe each lies in ([`lies_in`], row `PF11009`). Any other
/// face stays as it is: a lobe that is a hole beside a hole (a plate's outline round touching
/// pins) stays in the one loop, as it was, and so does a face where a loop's place is not proved.
/// Gives the face made, `Some(None)` where there is none. `None` where the draft does not take
/// the split; it may then hold half of it, and is not to be finished.
///
/// A blend asks it too, where a round's rail touches an edge of the face it rolls on (rows
/// `PF3143`, `PF11009`) or two rounds' rails end on one point of it (row `PF7932`).
///
/// **Cost.** A unit for each use walked, copied or enclosed (one stored in many numbers, a unit for
/// each: [`stored_uv`]), each part a lobe's area is refined through, and the region's own again for each
/// point asked against it, whether or not its boundary was read before.
///
/// # Errors
///
/// [`Halted`] where `budget` runs out or `stop` is set, with the draft as it was.
#[allow(clippy::option_option)] // refused, or taken with or without a face made
pub fn split_lobes(
    draft: &mut Draft,
    face: FaceId,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Option<FaceId>>, Halted> {
    let Some(rec) = draft.face(face).map(Face::record) else {
        return Ok(None);
    };
    let mut twice = None;
    for (at, lp) in rec.loops.iter().enumerate() {
        let mut passes = Vec::new();
        for (i, u) in lp.uses.iter().enumerate() {
            stop.check()?;
            budget.charge(1)?;
            let Some(e) = draft.edge(u.edge) else {
                return Ok(None);
            };
            if e.geometry().start(u.sense) == v {
                passes.push(i);
            }
        }
        if let [i0, i1] = passes[..] {
            twice = Some((at, lp, i0, i1));
            break;
        }
    }
    let Some((at, lp, i0, i1)) = twice else {
        return Ok(Some(None));
    };
    pay(lp, budget, stop)?;
    let (Some(first), Some(tail), Some(head)) =
        (lp.uses.get(i0..i1), lp.uses.get(i1..), lp.uses.get(..i0))
    else {
        return Ok(None);
    };
    let one = LoopRecord::new(first.to_vec());
    let other = LoopRecord::new(tail.iter().chain(head).cloned().collect());
    let mut outer = |l: &LoopRecord| -> Result<Option<bool>, Halted> {
        pay(l, budget, stop)?;
        l.is_outer_paid(&rec.surface, |work| {
            stop.check()?;
            budget.charge(u64::try_from(work).unwrap_or(u64::MAX))?;
            Ok(())
        })
    };
    let turns = [outer(&one)?, outer(&other)?];
    // a lobe that is a hole stays in the face only beside the face's own outer loop
    let mut beside = matches!(turns, [Some(true), Some(true)]);
    if matches!(turns, [Some(a), Some(b)] if a != b) {
        for (_, l) in rec.loops.iter().enumerate().filter(|&(k, _)| k != at) {
            beside = outer(l)? == Some(true);
            if beside {
                break;
            }
        }
    }
    let lobes = match turns {
        _ if !beside => return Ok(Some(None)),
        [_, Some(true)] => [one, other],
        _ => [other, one],
    };
    let Some([kept, moved]) = part_loops(rec, at, lobes, budget, stop)? else {
        return Ok(Some(None));
    };
    let apart = FaceRecord::new(rec.surface.clone(), rec.sides, moved);
    if draft.edit_face(face, |r| r.loops = kept).is_none() {
        return Ok(None);
    }
    let Ok(made) = draft.add_face(apart) else {
        return Ok(None);
    };
    Ok(draft
        .derive(made, Origin::Face(face))
        .is_ok()
        .then_some(Some(made)))
}

/// The loops of the two faces that `rec` falls into where its loop `at` is the two loops `parts`:
/// the first's with `rec`'s other loops outside the second, the second's with those in it
/// ([`lies_in`]). `None` where a loop's place is not proved. The cost is [`split_lobes`]'s.
///
/// # Errors
///
/// [`Halted`] where `budget` runs out or `stop` is set.
pub fn part_loops(
    rec: &FaceRecord,
    at: usize,
    [stays, apart]: [LoopRecord; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Vec<LoopRecord>; 2]>, Halted> {
    pay(&apart, budget, stop)?;
    let region = FaceRecord::new(rec.surface.clone(), rec.sides, vec![apart.clone()]);
    let (mut kept, mut moved) = (Vec::new(), vec![apart]);
    for (k, l) in rec.loops.iter().enumerate() {
        if k == at {
            kept.push(stays.clone());
            continue;
        }
        pay(l, budget, stop)?;
        match lies_in(l, &region, budget, stop)? {
            Some(true) => moved.push(l.clone()),
            Some(false) => kept.push(l.clone()),
            None => return Ok(None),
        }
    }
    Ok(Some([kept, moved]))
}

/// Whether loop `l` of a face lies in `region`, the part of the face within one of its other loops.
/// The loops of a face do not cross, so any point of `l` off the region's boundary tells: its uses'
/// starts and middles are asked in turn. `None` where every one is too near the boundary to tell.
fn lies_in(
    l: &LoopRecord,
    region: &FaceRecord,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, Halted> {
    for u in &l.uses {
        let points = match &u.geom {
            UseGeom::Pcurve { curve, interval } => {
                let middle = 0.5 * (interval.min() + interval.max());
                [Some(interval.min()), Some(middle)].map(|t| t.map(|t| curve.point(t)))
            }
            UseGeom::Point(p) => [Some(*p), None],
        };
        for p in points.into_iter().flatten() {
            for bound in &region.loops {
                pay(bound, budget, stop)?;
            }
            match region.contains_uv(p) {
                Some(UvSide::Inside) => return Ok(Some(true)),
                Some(UvSide::Outside) => return Ok(Some(false)),
                Some(UvSide::Near) | None => {}
            }
        }
    }
    Ok(None)
}

/// Why a face's loops were not read to the end: not that they could not be told, which is an answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Halted {
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The stop was set.
    Stopped,
}

impl From<Exhausted> for Halted {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for Halted {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

impl From<Halted> for LocalError {
    fn from(h: Halted) -> Self {
        match h {
            Halted::Exhausted(e) => scx_curve::CurveError::Exhausted(e).into(),
            Halted::Stopped => Self::Stopped,
        }
    }
}

/// Charges one walk over the uses of `l`, before it: a unit each, more for a trim stored in many
/// numbers ([`stored_uv`]).
fn pay(l: &LoopRecord, budget: &mut Budget, stop: &Stop) -> Result<(), Halted> {
    for u in &l.uses {
        stop.check()?;
        budget.charge(u64::try_from(stored_uv(&u.geom)).unwrap_or(u64::MAX))?;
    }
    Ok(())
}

/// The parameter of `q` on the circle or ellipse `c` (the angle of its projection on `c`'s
/// plane, scaled to the ellipse's semi-axes). `None` for any other curve.
fn angle_on(c: &Curve, q: Point3) -> Option<f64> {
    let (f, [a, b], sense) = match c {
        Curve::Circle(k) => (k.frame(), [k.radius().mm(); 2], k.sense()),
        Curve::Ellipse(k) => (k.frame(), [k.semi_x().mm(), k.semi_y().mm()], k.sense()),
        _ => return None,
    };
    let w = q - f.origin();
    let sy = match sense {
        Sense::Forward => 1.0,
        Sense::Reversed => -1.0,
    };
    Some(scx_num::fmath::atan2(
        sy * w.dot(f.y().as_vec()) / b,
        w.dot(f.x().as_vec()) / a,
    ))
}

/// The parameter of `q`'s foot on the NURBS curve `c` near `t` (its end there), past the
/// curve's domain on its end piece continued: Newton's steps on the squared distance, from
/// `t`, until a step no longer shrinks (the steps have reached the evaluation's rounding,
/// which no fixed width bounds: it grows with the coordinates' size). The caller checks the
/// point there against `q`, so a wrong stop is refused there, never kept. `None` where the
/// steps still shrink after 16, or the curve's speed vanishes.
fn run_on(c: &Curve, t: f64, q: Point3) -> Option<f64> {
    let mut t = t;
    let mut last = f64::INFINITY;
    for _ in 0..16 {
        let jet = c.jet::<1>(t, scx_nurbs::Approach::Above);
        let [d] = jet.d;
        let dd = d.dot(d);
        if dd.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return None;
        }
        let step = (q - jet.point).dot(d) / dd;
        // A step no smaller than the last is rounding noise: `t` is the foot to rounding.
        if step.abs().partial_cmp(&last) != Some(core::cmp::Ordering::Less) {
            return t.is_finite().then_some(t);
        }
        t += step;
        if step == 0.0 {
            return t.is_finite().then_some(t);
        }
        last = step.abs();
    }
    None
}

/// A certified record of edge `e`'s curve `c` run on over `interval`
/// ([`Claim::CurveOnSurfaces`]): the largest interval gap from each of its faces' surfaces,
/// each proved to the width of [`record_aim`] (as a kept record's, PF3009), so the record
/// states the run-on's own gap. `None` where a gap is not proved, or exceeds the zone times
/// [`MAX_ACCURACY_RATIO`] (the refusal limit).
fn run_on_record(
    body: &Brep,
    e: EdgeId,
    c: &Curve,
    interval: Extent1d,
    cx: &Cx<'_>,
) -> Option<Arc<Recorded>> {
    let zone = body.resolution().zone().mm();
    let limit = zone * MAX_ACCURACY_RATIO;
    let mut budget = cx.budget();
    let mut most = 0.0_f64;
    for fin in body.edge(e)?.fins() {
        let s = body.face(fin.face)?.surface();
        let gap =
            curve_surface_gap(c, &interval, s, record_aim(zone), &mut budget, cx.stop).ok()?;
        if gap.exceeds(limit) != Some(false) {
            return None;
        }
        most = most.max(gap.upper());
    }
    let bound = Length::from_mm(most);
    Some(Arc::new(Recorded {
        acc: Accuracy::new(bound)?,
        basis: Basis::Certified(Cert {
            claim: Claim::CurveOnSurfaces,
            bound,
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    }))
}

/// The sum of a point's coordinates' magnitudes.
fn mag(p: Point3) -> f64 {
    p.x.abs() + p.y.abs() + p.z.abs()
}

/// Row `PF11009`: a face's other loops shared out between its two parts.
#[cfg(test)]
mod part_tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_brep::EdgeUse;
    use scx_brep::ShellId;
    use scx_curve::{Chart, ChartKind, Curve2, Line2, OnChart};
    use scx_num::frame::Frame;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_surface::Plane;

    /// A square of half width `w` about `(x, y)`, a hole where `hole`.
    fn square([x, y]: [f64; 2], w: f64, hole: bool) -> LoopRecord {
        let mut corners = [[-w, -w], [w, -w], [w, w], [-w, w]].map(|[u, v]| [x + u, y + v]);
        if hole {
            corners.reverse();
        }
        let uses = (0..4_usize).map(|k| {
            let [a, b] = [k, (k + 1) % 4].map(|k| corners.get(k).copied().unwrap());
            let along = Vec2::new(b[0] - a[0], b[1] - a[1]);
            let geom = UseGeom::Pcurve {
                curve: Curve2::Line(Line2::new(Point2::new(a[0], a[1]), along).unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            EdgeUse::new(EdgeId::from_raw(0), Sense::Forward, geom)
        });
        LoopRecord::new(uses.collect())
    }

    /// Two parts 100 wide side by side, given as the first loop, and `n` holes of which every
    /// other one is in the second part, with `last` after them.
    fn face(n: u32, last: Option<LoopRecord>) -> (FaceRecord, [LoopRecord; 2]) {
        let parts = [[-60.0, 0.0], [60.0, 0.0]].map(|at| square(at, 50.0, false));
        let holes = (0..n).map(|k| {
            let x = if k % 2 == 0 { -60.0 } else { 60.0 };
            square([x, -45.0 + 90.0 * f64::from(k) / f64::from(n)], 0.01, true)
        });
        let whole = LoopRecord::new(parts.iter().flat_map(|l| l.uses.clone()).collect());
        let loops = core::iter::once(whole).chain(holes).chain(last).collect();
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let sides = [ShellId::from_raw(0); 2];
        (FaceRecord::new(plane, sides, loops), parts)
    }

    type Parted = Result<Option<[Vec<LoopRecord>; 2]>, Halted>;

    fn part(n: u32, last: Option<LoopRecord>, budget: &mut Budget, stop: &Stop) -> Parted {
        let (rec, parts) = face(n, last);
        part_loops(&rec, 0, parts, budget, stop)
    }

    /// Each hole goes with its part, and the work grows with the holes; a last loop whose place is
    /// not told is paid for with all those before it, and is an answer, not a halt.
    #[test]
    fn many_holes_go_with_their_parts() {
        let stop = Stop::new();
        for late in [false, true] {
            // the second part's own outline again: every point of it is on the boundary
            let last = || late.then(|| square([60.0, 0.0], 50.0, true));
            let mut used = Vec::new();
            for n in [50, 100, 200] {
                let mut budget = Budget::unlimited();
                let got = part(n, last(), &mut budget, &stop).unwrap();
                let shared = got.map(|parts| parts.map(|l| l.len()));
                let want = 1 + n as usize / 2;
                assert_eq!(shared, (!late).then_some([want; 2]), "{n}");
                used.push(budget.used());
            }
            let [a, b, c] = used[..] else { unreachable!() };
            assert_eq!(c - b, 2 * (b - a), "{late}: {used:?}");
        }
    }

    /// Every short grant gives the budget's answer, never "not told"; so does a stop.
    #[test]
    fn a_short_grant_or_a_stop_is_not_an_unread_place() {
        let stop = Stop::new();
        for late in [false, true] {
            let last = || late.then(|| square([60.0, 0.0], 50.0, true));
            let mut budget = Budget::unlimited();
            let whole = part(6, last(), &mut budget, &stop);
            for grant in 0..budget.used() {
                let got = part(6, last(), &mut Budget::new(grant), &stop);
                assert!(matches!(got, Err(Halted::Exhausted(_))), "{late} {grant}");
            }
            assert_eq!(
                part(6, last(), &mut Budget::new(budget.used()), &stop),
                whole
            );
        }
        stop.set();
        let got = part(6, None, &mut Budget::unlimited(), &stop);
        assert_eq!(got, Err(Halted::Stopped));
    }

    /// A trim on a chart holds few numbers of its own, and is walked by those of its space curve.
    #[test]
    fn a_trim_on_a_chart_is_paid_by_the_curve_beneath() {
        let n = 400_u32;
        let points = (0..=n).map(|i| [f64::from(i), 0.0, 0.0]);
        let ends = [0.0, f64::from(n)];
        let knots = core::iter::once(ends[0])
            .chain((0..=n).map(f64::from))
            .chain([ends[1]])
            .collect();
        let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
        let line = scx_nurbs::NurbsCurve::new(knots, points.collect(), None).unwrap();
        let chart = Chart::new(Frame::WORLD, Sense::Forward, ChartKind::Plane).unwrap();
        let interval = Extent1d::new(ends[0], ends[1]).unwrap();
        let from_to = ends.map(|x| Point2::new(x, 0.0));
        let trim = OnChart::new(Curve::Nurbs(line.into()), chart, interval, from_to).unwrap();
        let geom = UseGeom::Pcurve {
            curve: trim.into(),
            interval,
        };
        let l = LoopRecord::new(vec![EdgeUse::new(
            EdgeId::from_raw(0),
            Sense::Forward,
            geom,
        )]);
        let mut budget = Budget::unlimited();
        pay(&l, &mut budget, &Stop::new()).unwrap();
        assert_eq!(budget.used(), 1 + 401 + 403);
    }
}

/// Row `PF12548`: what the look for a face in lobes pays, found or not.
#[cfg(test)]
mod look_tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_num::error::ErrorKind;
    use scx_num::frame::Frame;
    use scx_surface::Plane;

    /// Many walls at one touch: a moved one at the end, or none, is told for a unit each. A grant one short
    /// is the budget's answer, and a stop set on the way is heard at the next block.
    #[test]
    fn every_fin_of_a_touch_is_paid_found_or_not() {
        let many = 10 * BLOCK as u32;
        let fins: Vec<Fin> = (0..many)
            .map(|i| Fin::new(FaceId::from_raw(i), Sense::Forward))
            .collect();
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let all = u64::from(many);
        for (face, found) in [(many - 1, true), (many, false)] {
            let moved = BTreeMap::from([(FaceId::from_raw(face), plane.clone())]);
            let look = |grant: u64, stop_after: Option<u64>| {
                let (budget, stop) = (&mut Budget::new(grant), Stop::new());
                let mut meter = Meter::new(budget, &stop);
                meter.stop_after = stop_after;
                let told = any_moved(&fins, &moved, &mut meter);
                (told, budget.used())
            };
            assert_eq!(look(all, None), (Ok(found), all));
            let (short, _) = look(all - 1, None);
            assert_eq!(short.unwrap_err().kind(), ErrorKind::Exhausted, "{found}");
            let (stopped, used) = look(all, Some(all / 2));
            assert_eq!(stopped, Err(LocalError::Stopped), "{found}");
            assert_eq!(used, all / 2, "{found}");
        }
    }
}
