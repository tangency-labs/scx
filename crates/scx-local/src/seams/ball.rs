// Written for solidcorex. Apache-2.0.
//! The seam of a kept ball laid again where the rims of its face move (row `PF7666`).
//!
//! A capsule's ball may have its poles anywhere: they are its parameterisation, not the solid's.
//! When the wall beside it moves, the ball keeps its surface and its rim goes to another circle.
//! Where the ball's axis is the rim's, the rim's vertex slides along the seam's own meridian and
//! nothing else changes. About any other axis two things happen that the seam's edges cannot
//! follow: the wall's seam and the ball's, which end on the rim at one vertex, meet the new rim
//! at two places; and the rim may pass over a pole, after which it no longer runs round the
//! axis and the face has no seam at all, or gains one.
//!
//! So the seam and pole edges of such a face are taken out before the vertices are placed (the
//! rims' vertices are then the walls' own), and laid again from where the rims now lie
//! ([`write`]). The surface is not turned: the seam is the ball's own meridian, ended where it
//! meets the rims. Every place is a closed form: the rims are circles on the ball, so which side of
//! one a pole is on is told by their angles from its axis, and the meridian meets it at the two angles
//! `atan2(n.x, n.z) ± acos(h / (r |n|))` from the pole.
//!
//! The pin places the ball about the rim's axis first (`shell_seams::poles_clear_of_rims`).

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::record::{EdgeGeom, EdgeShape, EdgeUse, Fin, LoopRecord, UseGeom, VertexRecord};
use scx_brep::{Absent, Brep, Changes, Draft, EdgeId, Entity, Face, FaceId, SplitError, VertexId};
use scx_curve::{Circle, Curve};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{acos, atan2, cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::tol::rounding_of_copies;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Sphere, Surface};

use crate::error::{LocalDefect, LocalError};

/// Why no seam can be laid on a ball, read from its rims before anything is changed ([`read`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Unlaid {
    /// A pole of the ball lies on a rim, which this edge is part of, or so near it that its side
    /// is not told.
    PoleOnRim(EdgeId),
    /// The face is no ball, or its rims are not circles apart from each other.
    Rims,
}

/// A kept ball whose seam is laid again on its moved rims.
#[derive(Clone, Debug)]
pub(crate) struct Lifted {
    /// The seam and pole edges it had.
    pub(crate) own: BTreeSet<EdgeId>,
    /// Each rim's edges, with the ball's farthest point on the face's side of it. A wall round the
    /// axis of a rim meets the ball on both sides of it, as near on the one as on the other; the
    /// ball's corners say nothing of the side where they all lie on the rim, as they do with its
    /// poles there.
    pub(crate) sides: Vec<(BTreeSet<EdgeId>, Point3)>,
}

/// The seam and pole edges of the kept ball `face`, to be laid again ([`write`]), when the faces
/// that `new` gives a surface move a rim of it that runs round another axis than the ball's.
/// `None` where it keeps its seam: no rim moves, every one that does is a parallel, or a rim is
/// no circle, before the move or after it.
pub(crate) fn lifted<'s>(
    body: &Brep,
    face: Face<'_>,
    new: impl Fn(FaceId) -> Option<&'s Surface>,
    zone: f64,
) -> Option<Lifted> {
    let Surface::Sphere(sphere) = face.surface() else {
        return None;
    };
    let ball = Ball::of(sphere)?;
    let mut own = BTreeSet::new();
    let mut leans = false;
    let mut real = Vec::new();
    let mut sides = Vec::new();
    for u in face.record().loops.iter().flat_map(|l| &l.uses) {
        let edge = body.edge(u.edge)?;
        if goes(edge.geometry(), edge.fins(), |f| f == face.id())? {
            own.insert(u.edge);
        } else {
            real.push(u.clone());
        }
    }
    let ends = |e: EdgeId| body.edge(e).map(|e| e.geometry().ends);
    for chain in chains(real, ends)? {
        let (_, about) = rim_of(&chain, |e| body.edge(e).map(scx_brep::Edge::geometry), zone)?;
        sides.push((
            chain.iter().map(|u| u.edge).collect(),
            ball.centre + about * (ball.sign * ball.r),
        ));
        let mut to: Option<&Surface> = None;
        let mut moved = 0;
        for u in &chain {
            let others = body.edge(u.edge)?.fins().map(|f| f.face);
            let Some(s) = others.filter(|&f| f != face.id()).find_map(&new) else {
                continue;
            };
            // the arcs of one rim still lie on one circle
            if to.is_some_and(|t| !one_support(t, s, zone)) {
                return None;
            }
            to = Some(s);
            moved += 1;
        }
        let Some(to) = to else { continue };
        if moved != chain.len() {
            return None;
        }
        let axis = match to {
            Surface::Plane(p) => p.frame().z().as_vec(),
            Surface::Cylinder(c) => ball.through(c.frame(), zone)?,
            Surface::Cone(c) => ball.through(c.frame(), zone)?,
            _ => return None,
        };
        leans |= !scx_num::tol::are_parallel(axis, ball.z, PARALLEL_ANGLE_RAD);
    }
    leans.then_some(Lifted { own, sides })
}

/// Whether two walls' surfaces cut a ball in the same circle.
fn one_support(a: &Surface, b: &Surface, zone: f64) -> bool {
    match (a, b) {
        (Surface::Cylinder(a), Surface::Cylinder(b)) => {
            let z = a.frame().z().as_vec();
            let d = b.frame().origin() - a.frame().origin();
            (a.radius().mm() - b.radius().mm()).abs() <= zone
                && (d - z * d.dot(z)).length() <= zone
                && scx_num::tol::are_parallel(z, b.frame().z().as_vec(), PARALLEL_ANGLE_RAD)
        }
        (a, b) => a == b,
    }
}

/// Whether an edge with a use in the faces `among` lies inside them, so that it goes where they are
/// written as one: a seam or a split, used once in each sense and by nothing else, or a pole. An
/// edge they use once is a rim, whether another face is past it or, on a sheet, nothing. `None` for
/// any other: a pole edge that another face uses too, or an edge used twice that is no such pair.
pub(super) fn goes(
    geom: &EdgeGeom,
    fins: impl ExactSizeIterator<Item = Fin>,
    among: impl Fn(FaceId) -> bool,
) -> Option<bool> {
    let all = fins.len();
    let inside: Vec<Sense> = fins.filter(|f| among(f.face)).map(|f| f.sense).collect();
    match (&geom.shape, inside.as_slice()) {
        (EdgeShape::Collapsed, uses) => (uses.len() == all).then_some(true),
        (_, [_]) => Some(false),
        (_, [a, b]) if all == 2 && a != b => Some(true),
        _ => None,
    }
}

/// A ball by its own parameters: its centre, its radius, the direction of its seam's middle and
/// of its upper pole.
struct Ball {
    centre: Point3,
    r: f64,
    x: Vec3,
    z: Vec3,
    sign: f64,
}

impl Ball {
    fn of(s: &Sphere) -> Option<Self> {
        let (centre, r) = (s.frame().origin(), s.radius().mm());
        let on = Surface::Sphere(*s);
        let at = |v: f64| (on.point(Point2::new(0.0, v)) - centre) * (1.0 / r);
        (r > 0.0).then(|| Self {
            centre,
            r,
            // `v` is the latitude over `[0, 1]`, the upper pole at 1
            x: at(0.5),
            z: at(1.0),
            sign: s.sense().sign(),
        })
    }

    /// The direction of the axis of `f`, where it runs through the centre.
    fn through(&self, f: &Frame, zone: f64) -> Option<Vec3> {
        let z = f.z().as_vec();
        let d = self.centre - f.origin();
        ((d - z * d.dot(z)).length() <= zone).then_some(z)
    }

    /// The seam's point at `a` from the upper pole.
    fn seam(&self, a: f64) -> Point3 {
        self.centre + (self.z * cos(a) + self.x * sin(a)) * self.r
    }

    /// The seam from `a` to `b` (`a < b`, from the upper pole), its edge running up from `b`.
    fn meridian(&self, a: f64, b: f64) -> Option<EdgeShape> {
        let plane = Frame::new(self.centre, self.x.cross(self.z), self.x)?;
        let r = scx_num::units::Length::from_mm(self.r);
        let quarter = core::f64::consts::FRAC_PI_2;
        Some(EdgeShape::Curve {
            curve: Curve::Circle(Circle::new(plane, r, Sense::Forward).ok()?),
            interval: Extent1d::new(quarter - b, quarter - a)?,
        })
    }
}

/// `uses` as closed chains, each end to start, in their order; `None` where they do not close or
/// one vertex starts two of them.
fn chains(
    mut uses: Vec<EdgeUse>,
    ends: impl Fn(EdgeId) -> Option<[VertexId; 2]>,
) -> Option<Vec<Vec<EdgeUse>>> {
    let run = |u: &EdgeUse| {
        ends(u.edge).map(|[a, b]| match u.sense {
            Sense::Forward => [a, b],
            Sense::Reversed => [b, a],
        })
    };
    let mut starts = BTreeSet::new();
    for u in &uses {
        if !starts.insert(run(u)?[0]) {
            return None;
        }
    }
    let mut out = Vec::new();
    while !uses.is_empty() {
        let first = uses.remove(0);
        let [from, mut at] = run(&first)?;
        let mut chain = vec![first];
        while at != from {
            let i = uses
                .iter()
                .position(|u| run(u).is_some_and(|r| r[0] == at))?;
            let u = uses.remove(i);
            at = run(&u)?[1];
            chain.push(u);
        }
        out.push(chain);
    }
    Some(out)
}

/// A rim's circle: its centre, and the axis it runs counter-clockwise about.
fn rim_of<'g>(
    chain: &[EdgeUse],
    geom: impl Fn(EdgeId) -> Option<&'g EdgeGeom>,
    zone: f64,
) -> Option<(Point3, Vec3)> {
    let mut found: Option<(Point3, Vec3, f64)> = None;
    for u in chain {
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } = &geom(u.edge)?.shape
        else {
            return None;
        };
        let axis = c.frame().z().as_vec() * (c.sense().sign() * u.sense.sign());
        let (at, r) = (c.frame().origin(), c.radius().mm());
        match found {
            None => found = Some((at, axis, r)),
            Some((o, z, s)) => {
                // the rim's points, not its axis, stand within the zone
                if (at - o).length() > zone
                    || (r - s).abs() > zone
                    || (axis - z).length() * r > zone
                {
                    return None;
                }
            }
        }
    }
    found.map(|(o, z, _)| (o, z))
}

/// One rim of the face: its uses in order, and the plane of its circle, the face on the side
/// `n . (p - centre) > h`.
struct Rim {
    uses: Vec<EdgeUse>,
    n: Vec3,
    h: f64,
    /// Whether it leaves the ball's upper and lower pole on the face's side.
    holds: [bool; 2],
    /// Where the seam's meridian meets it, from the upper pole.
    meets: Vec<f64>,
}

/// One end of the seam: the ball's pole, or a rim that runs round the axis.
#[derive(Clone, Copy)]
enum End {
    Pole(f64),
    Rim(usize),
}

/// A ball's new seam as [`read`] from its rims, for [`write`].
pub(crate) struct Laying {
    ball: Ball,
    rims: Vec<Rim>,
    seam: Seam,
}

/// A stop down a seam: the angles from the upper pole at which it arrives and leaves, one but at a
/// hole, and the rim there, `None` at a pole.
type Stop = (f64, f64, Option<usize>);

/// The seam a face has.
enum Seam {
    /// None: both poles are off the face, or on its one rim. The poles on the rim, by their angles
    /// from the upper.
    Without(Vec<f64>),
    /// Its stops, from its upper end to its lower.
    Stops(Vec<Stop>),
}

/// `body` with the faces `flats` gone and the sphere face `dome` run on over them: the ball's part
/// that its other rims bound, with the ball's own seam laid on it, and the changes. `None` where an
/// edge of `flats` is not on `dome`, what is left of the dome's rims are not circles apart from each
/// other, or one of them runs through a pole and the face holds the other pole or has a rim round
/// the axis ([`read`]).
///
/// # Errors
///
/// [`LocalDefect::Cap`], naming `dome`, where those tests take the dome and the edit then fails:
/// never `None`, which would leave the caller to build on without the ball run on.
/// [`LocalError::Stopped`] where the caller stopped it.
pub fn ball_run_on(
    body: &Brep,
    dome: FaceId,
    flats: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Result<Option<(Brep, Changes)>, LocalError> {
    let res = cx.doc.resolution();
    let Some(own) = own_with(body, dome, flats) else {
        return Ok(None);
    };
    let mut draft = body.edit();
    let Ok(laying) = read(&draft, &[dome], &own, res) else {
        return Ok(None);
    };
    let edit = || -> Result<(), LocalDefect> {
        let mut corners = BTreeSet::new();
        for &f in flats {
            for u in body.face(f).ok_or_else(|| absent(f.into()))?.uses() {
                corners.extend(u.edge().geometry().ends);
            }
            draft.remove_face(f).ok_or_else(|| absent(f.into()))?;
        }
        let fits = write(&mut draft, dome, &own, laying, res)?;
        // A corner of the flats goes with them. Where anything else ends at it, `finish` refuses.
        for v in corners {
            if draft.vertex(v).is_some() && !on(&draft, dome, v) {
                draft.remove_vertex(v).ok_or_else(|| absent(v.into()))?;
            }
        }
        pcurves(&mut draft, dome, fits, cx)
    };
    let made = edit().and_then(|()| {
        let made = draft.finish(cx.doc);
        made.map_err(|un| LocalDefect::Finish(un.cause))
    });
    made.map(Some).map_err(|cause| match cx.stop.check() {
        Err(_) => LocalError::Stopped,
        Ok(()) => LocalError::Defect(LocalDefect::Cap {
            face: dome,
            cause: Box::new(cause),
        }),
    })
}

/// Writes the pcurves of ball `g` as [`write`] says: fitted where `fits`, else in closed form.
fn pcurves(draft: &mut Draft, g: FaceId, fits: bool, cx: &Cx<'_>) -> Result<(), LocalDefect> {
    if fits {
        let (proofs, mut budget) = (cx.settings.proofs, cx.budget());
        draft
            .write_pcurves_fitting(g, cx.doc, proofs, &mut budget, cx.stop)
            .map(|_| ())
    } else {
        draft.write_pcurves(g, cx.doc)
    }
    .map_err(LocalDefect::Pcurves)
}

/// The faces `pieces` of `draft` made the first of them (row `PF7876`): the ball's part that their
/// rims bound, with the ball's own seam laid on it, whatever the edges between the pieces were. The
/// corners those leave on the rims stay, and so does a rim with nothing past it, a sheet's.
/// `false`, and nothing changed, where the pieces are not one connected part of one stored sphere
/// with the same shells on its sides, an edge of theirs has more than two fins, or the rims are not
/// what [`read`] takes: circles apart from each other, no pole on one beside another end of the seam.
///
/// # Errors
///
/// [`LocalError::Defect`] where those tests take the pieces and the edit then fails;
/// [`LocalError::Stopped`] where the caller stopped it.
pub fn ball_in_one(
    draft: &mut Draft,
    pieces: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Result<bool, LocalError> {
    let res = cx.doc.resolution();
    let faces: Vec<FaceId> = pieces.iter().copied().collect();
    let (Some(own), Some(&g)) = (between(draft, pieces), faces.first()) else {
        return Ok(false);
    };
    let Ok(laying) = read(draft, &faces, &own, res) else {
        return Ok(false);
    };
    let edit = || -> Result<(), LocalDefect> {
        for &f in faces.iter().filter(|&&f| f != g) {
            draft.merge_face(f, g).ok_or_else(|| absent(f.into()))?;
        }
        let fits = write(draft, g, &own, laying, res)?;
        pcurves(draft, g, fits, cx)
    };
    edit()
        .map(|()| true)
        .map_err(|cause| match cx.stop.check() {
            Err(_) => LocalError::Stopped,
            Ok(()) => LocalError::Defect(cause),
        })
}

/// `body` with the ball of `face` placed about the axis its several rims share, and its seam laid
/// down it from a vertex of the first; `None` where they share none, it is the ball's own, or a pole
/// of the new placing is on a rim. The same point set, facing the same way.
pub(super) fn about_rims(body: &Brep, face: Face<'_>, cx: &Cx<'_>) -> Option<(Brep, Changes)> {
    let res = cx.doc.resolution();
    let (Surface::Sphere(sphere), g) = (face.surface(), face.id()) else {
        return None;
    };
    let ball = Ball::of(sphere)?;
    let own = own_with(body, g, &BTreeSet::new())?;
    let geom = |e: EdgeId| body.edge(e).map(scx_brep::Edge::geometry);
    let real = (face.record().loops.iter().flat_map(|l| &l.uses))
        .filter(|u| !own.contains(&u.edge))
        .cloned()
        .collect();
    let rims = chains(real, |e| geom(e).map(|g| g.ends))?;
    let first = rims.first()?.first()?;
    let mut axis: Option<Vec3> = None;
    for rim in &rims {
        let (_, about) = rim_of(rim, geom, res.zone().mm())?;
        if !scx_num::tol::are_parallel(*axis.get_or_insert(about), about, PARALLEL_ANGLE_RAD) {
            return None;
        }
    }
    let axis = axis.filter(|&a| !scx_num::tol::are_parallel(a, ball.z, PARALLEL_ANGLE_RAD))?;
    let out = body.vertex(geom(first.edge)?.ends[0])?.point() - ball.centre;
    let frame = Frame::new(ball.centre, axis, out - axis * out.dot(axis))?;
    let placed = Sphere::new(frame, sphere.radius(), sphere.sense()).ok()?;
    let mut draft = body.edit();
    draft.edit_face(g, |rec| rec.surface = Surface::Sphere(placed))?;
    let laying = read(&draft, &[g], &own, res).ok()?;
    let fits = write(&mut draft, g, &own, laying, res).ok()?;
    pcurves(&mut draft, g, fits, cx).ok()?;
    draft.finish(cx.doc).ok()
}

/// The edges between the faces `pieces`, with their seams and poles; `None` where the pieces are not
/// one part of one stored sphere, joined through those edges, with the same shells on its sides, or
/// an edge of theirs has more than two fins.
fn between(draft: &Draft, pieces: &BTreeSet<FaceId>) -> Option<BTreeSet<EdgeId>> {
    let first = draft.face(*pieces.first()?)?;
    if !matches!(first.surface(), Surface::Sphere(_)) {
        return None;
    }
    let mut own = BTreeSet::new();
    for &f in pieces {
        let face = draft.face(f)?;
        if face.surface() != first.surface() || face.record().sides != first.record().sides {
            return None;
        }
        for u in face.record().loops.iter().flat_map(|l| &l.uses) {
            let edge = draft.edge(u.edge)?;
            if edge.fins().len() > 2 {
                return None;
            }
            if goes(edge.geometry(), edge.fins(), |f| pieces.contains(&f))? {
                own.insert(u.edge);
            }
        }
    }
    let mut reached = BTreeSet::new();
    let mut next = vec![first.id()];
    while let Some(f) = next.pop() {
        if reached.insert(f) {
            let uses = draft.face(f)?.record().loops.iter().flat_map(|l| &l.uses);
            for u in uses.filter(|u| own.contains(&u.edge)) {
                next.extend(draft.edge(u.edge)?.fins().map(|n| n.face));
            }
        }
    }
    (reached == *pieces).then_some(own)
}

/// The seam and pole edges of `dome` with the edges of `flats`; `None` where one of those is not
/// between `dome` and its flat alone.
fn own_with(body: &Brep, dome: FaceId, flats: &BTreeSet<FaceId>) -> Option<BTreeSet<EdgeId>> {
    let mut own = BTreeSet::new();
    for &f in flats {
        for u in body.face(f)?.uses() {
            // their senses say nothing: the two surfaces need not face the same way out
            let edge = u.edge();
            if edge.fins().len() != 2 || !edge.fins().any(|n| n.face == dome) {
                return None;
            }
            own.insert(edge.id());
        }
    }
    for u in body.face(dome)?.uses() {
        let edge = u.edge();
        if goes(edge.geometry(), edge.fins(), |g| g == dome)? {
            own.insert(edge.id());
        }
    }
    Some(own)
}

/// Whether an edge of face `g` ends at `v`.
fn on(draft: &Draft, g: FaceId, v: VertexId) -> bool {
    let loops = draft.face(g).into_iter().flat_map(|f| &f.record().loops);
    loops
        .flat_map(|l| &l.uses)
        .filter_map(|u| draft.edge(u.edge))
        .any(|e| e.geometry().ends.contains(&v))
}

fn absent(entity: Entity) -> LocalDefect {
    LocalDefect::Absent(Absent { entity })
}

/// The seam of the ball that the faces `on` are of, read from where their rims lie in `draft`, whose
/// loops may still hold the edges `own` that [`write`] takes out.
pub(crate) fn read(
    draft: &Draft,
    on: &[FaceId],
    own: &BTreeSet<EdgeId>,
    res: Resolution,
) -> Result<Laying, Unlaid> {
    let zone = res.zone().mm();
    let mut ball = None;
    let mut real: Vec<EdgeUse> = Vec::new();
    for &g in on {
        let face = draft.face(g).ok_or(Unlaid::Rims)?;
        let Surface::Sphere(sphere) = face.surface() else {
            return Err(Unlaid::Rims);
        };
        ball = ball.or_else(|| Ball::of(sphere));
        let uses = face.record().loops.iter().flat_map(|l| &l.uses);
        real.extend(uses.filter(|u| !own.contains(&u.edge)).cloned());
    }
    let ball = ball.ok_or(Unlaid::Rims)?;
    let chains = chains(real, |e| draft.edge(e).map(|e| e.geometry().ends)).ok_or(Unlaid::Rims)?;
    let mut rims = Vec::new();
    for uses in chains {
        let (at, axis) = rim_of(&uses, |e| draft.edge(e).map(scx_brep::Edge::geometry), zone)
            .ok_or(Unlaid::Rims)?;
        // The face lies to the left of its loops seen against its normal, the ball's outward one
        // for a forward sphere.
        let n = axis * ball.sign;
        rims.push(Rim {
            h: (at - ball.centre).dot(n),
            uses,
            n,
            holds: [false; 2],
            meets: Vec::new(),
        });
    }
    // The poles in the face, and the rims that part them.
    let mut inside = [true; 2];
    let mut round = Vec::new();
    let mut on_rim = [false; 2];
    let mut through = None;
    for (i, rim) in rims.iter_mut().enumerate() {
        let edge = rim.uses.first().map(|u| u.edge).ok_or(Unlaid::Rims)?;
        let mut here = [false; 2];
        let poles = [ball.z, -ball.z].into_iter();
        for ((z, on), holds) in poles.zip(&mut here).zip(&mut rim.holds) {
            match beside(draft, &rim.uses, &ball, z, res).ok_or(Unlaid::PoleOnRim(edge))? {
                Beside::On => *on = true,
                Beside::Off { held } => *holds = held,
            }
        }
        if here != [false; 2] {
            // The rim runs through a pole: a pole edge there parts its arcs, and where the ball's
            // other pole is no inner point of the face, and no rim runs round the axis, the face
            // has no seam.
            if through.is_some() || rim.holds != [false; 2] {
                return Err(Unlaid::PoleOnRim(edge));
            }
            through = Some(edge);
            on_rim = here;
            inside = [false; 2];
            continue;
        }
        for (held, side) in inside.iter_mut().zip(rim.holds) {
            *held &= side;
        }
        if rim.holds[0] != rim.holds[1] {
            round.push((i, rim.holds[0]));
        }
    }
    if let Some(edge) = through.filter(|_| !round.is_empty()) {
        return Err(Unlaid::PoleOnRim(edge));
    }
    let [upper_in, lower_in] = inside;
    let end = |upper: bool| -> Result<End, Unlaid> {
        let held = if upper { upper_in } else { lower_in };
        if held {
            return Ok(End::Pole(if upper { 0.0 } else { core::f64::consts::PI }));
        }
        // the rim that keeps the face off this pole
        let mut off = round.iter().filter(|(_, holds)| *holds != upper);
        match (off.next(), off.next()) {
            (Some(&(i, _)), None) => Ok(End::Rim(i)),
            _ => Err(Unlaid::Rims),
        }
    };
    // Both poles off the face and no rim between them: no loop runs round the axis, and the face
    // has no seam.
    let ends = if round.is_empty() && inside == [false; 2] {
        None
    } else {
        Some([end(true)?, end(false)?])
    };
    if ends.is_none() {
        // The outer loop first: the one with both poles on its other side.
        rims.sort_by_key(|rim| rim.h < 0.0);
    } else {
        for rim in &mut rims {
            let (nz, nx) = (rim.n.dot(ball.z), rim.n.dot(ball.x));
            let reach = ball.r * (nz * nz + nx * nx).sqrt();
            if rim.h.abs() >= reach {
                continue;
            }
            let (mid, half) = (atan2(nx, nz), acos(rim.h / reach));
            rim.meets = [mid - half, mid + half]
                .map(|a| a.rem_euclid(core::f64::consts::TAU))
                .into_iter()
                .filter(|a| *a < core::f64::consts::PI)
                .collect();
            rim.meets.sort_by(f64::total_cmp);
        }
    }
    let seam = match ends {
        None => Seam::Without(
            (on_rim.into_iter().zip([0.0, core::f64::consts::PI]))
                .filter_map(|(on, a)| on.then_some(a))
                .collect(),
        ),
        Some(ends) => Seam::Stops(stops(&rims, ends).ok_or(Unlaid::Rims)?),
    };
    // each stop on a rim is a place of it, as for the poles above: `write` finds them all
    if let Seam::Stops(stops) = &seam {
        for (a, b, rim) in stops {
            let Some(rim) = rim.and_then(|i| rims.get(i)) else {
                continue;
            };
            for a in [*a, *b] {
                let place = place_at(draft, &rim.uses, ball.seam(a), ALLOWANCE * zone);
                place.ok().flatten().ok_or(Unlaid::Rims)?;
            }
        }
    }
    Ok(Laying { ball, rims, seam })
}

/// Where a pole of a ball is to a rim of its face.
enum Beside {
    /// On it, at a place where [`vertex_at`] puts a vertex.
    On,
    /// Off it, in the part of the ball on the face's side of it or not.
    Off { held: bool },
}

/// How far off a rim a pole of `ball` is still on it: the zone, within which a body's check takes a
/// use that passes a pole as through it. A latitude read off a height loses a factor `r / d` at `d`
/// from the pole, so the check's reading of a rim one zone off is out by the copies' rounding times
/// that.
fn on_pole(ball: &Ball, res: Resolution) -> f64 {
    let zone = res.zone().mm();
    let size = (Point3::ORIGIN - ball.centre).length() + ball.r;
    zone + rounding_of_copies(size).mm() * ball.r / zone
}

/// Where the pole of `ball` in the direction `z` is to the rim `uses`; `None` where that is not told.
///
/// On the rim is within [`on_pole`] of a vertex of it or of a point on one of its arcs, measured to the
/// circle itself: the pole's height over the circle's plane is less by the sine of the rim's angle from
/// its axis, much less for a small rim. Off it, the side is read on the ball, `r (phi - theta)`, with
/// `phi` the rim's angle from its axis and `theta` the pole's. It is told where it is more than that
/// and than the arc's recorded accuracy, and is the same for every arc.
fn beside(
    draft: &Draft,
    uses: &[EdgeUse],
    ball: &Ball,
    z: Vec3,
    res: Resolution,
) -> Option<Beside> {
    let on = on_pole(ball, res);
    let pole = ball.centre + z * ball.r;
    if place_at(draft, uses, pole, on).ok()?.is_some() {
        return Some(Beside::On);
    }
    let mut side = None;
    for u in uses {
        let geom = draft.edge(u.edge)?.geometry();
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } = &geom.shape
        else {
            return None;
        };
        let n = c.frame().z().as_vec() * (c.sense().sign() * u.sense.sign() * ball.sign);
        let phi = atan2(c.radius().mm(), (c.frame().origin() - ball.centre).dot(n));
        let past = ball.r * (phi - atan2(z.cross(n).length(), z.dot(n)));
        let accuracy = geom.accuracy.as_ref().and_then(|a| a.stated());
        let told = accuracy.map_or(on, |a| a.length().mm().max(on));
        let held = past > 0.0;
        if past.abs() <= told || *side.get_or_insert(held) != held {
            return None;
        }
    }
    side.map(|held| Beside::Off { held })
}

/// The stops down the seam from `ends[0]`, the upper, to `ends[1]`, past the rims it crosses
/// between.
fn stops(rims: &[Rim], ends: [End; 2]) -> Option<Vec<Stop>> {
    let mut stops: Vec<Stop> = Vec::new();
    for e in ends {
        stops.push(match e {
            End::Pole(a) => (a, a, None),
            End::Rim(i) => match rims.get(i)?.meets.as_slice() {
                &[a] => (a, a, Some(i)),
                _ => return None,
            },
        });
    }
    let is_end = |i: usize| ends.iter().any(|e| matches!(e, End::Rim(j) if *j == i));
    for (i, rim) in rims.iter().enumerate().filter(|(i, _)| !is_end(*i)) {
        match rim.meets.as_slice() {
            [] => {}
            &[a, b] => stops.push((a, b, Some(i))),
            _ => return None,
        }
    }
    stops.sort_by(|a, b| a.0.total_cmp(&b.0));
    Some(stops)
}

/// Lays the seam that [`read`] gave on ball `g` in `draft`, the edges `own` taken out. The pcurves
/// are left to the caller: `true` where a rim runs through a pole, whose arcs there have no closed
/// form and are fitted (but one that is a meridian).
pub(crate) fn write(
    draft: &mut Draft,
    g: FaceId,
    own: &BTreeSet<EdgeId>,
    laying: Laying,
    res: Resolution,
) -> Result<bool, LocalDefect> {
    let Laying { ball, rims, seam } = laying;
    let loops = rims.into_iter().map(|r| LoopRecord::new(r.uses)).collect();
    draft
        .edit_face(g, |rec| rec.loops = loops)
        .ok_or_else(|| absent(g.into()))?;
    remove(draft, own)?;
    match seam {
        Seam::Without(poles) => {
            for &a in &poles {
                pole_on_rim(draft, g, ball.seam(a), on_pole(&ball, res))?;
            }
            Ok(!poles.is_empty())
        }
        Seam::Stops(stops) => lay_between(draft, g, &ball, &stops, res.zone().mm()).map(|()| false),
    }
}

/// Puts a pole edge at `p`, a pole of ball `g` on its one rim to `within`, between the rim's arcs
/// there.
fn pole_on_rim(draft: &mut Draft, g: FaceId, p: Point3, within: f64) -> Result<(), LocalDefect> {
    let v = vertex_at(draft, g, p, within)?;
    let mut at = None;
    let face = draft.face(g).ok_or_else(|| absent(g.into()))?;
    for (l, lp) in face.record().loops.iter().enumerate() {
        for (i, u) in lp.uses.iter().enumerate() {
            if start(draft, u)? == v {
                at = Some((l, i));
            }
        }
    }
    let (l, i) = at.ok_or(LocalDefect::Boundary)?;
    let shape = EdgeGeom::new(EdgeShape::Collapsed, [v, v]);
    let pole = draft.add_edge(shape).map_err(LocalDefect::Full)?;
    let here = UseGeom::Point(Point2::new(0.0, 0.0));
    draft
        .edit_face(g, |rec| {
            let lp = rec.loops.get_mut(l)?;
            lp.uses.insert(i, EdgeUse::new(pole, Sense::Forward, here));
            Some(())
        })
        .flatten()
        .ok_or_else(|| absent(g.into()))
}

/// The vertex the use `u` starts at.
fn start(draft: &Draft, u: &EdgeUse) -> Result<VertexId, LocalDefect> {
    let edge = draft.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
    let [a, b] = edge.geometry().ends;
    Ok(if u.sense == Sense::Forward { a } else { b })
}

/// Takes the edges `own`, used by no loop any more, out of `draft` with the vertices only they
/// ended at.
fn remove(draft: &mut Draft, own: &BTreeSet<EdgeId>) -> Result<(), LocalDefect> {
    let mut at = BTreeSet::new();
    for &e in own {
        let edge = draft.edge(e).ok_or_else(|| absent(e.into()))?;
        at.extend(edge.geometry().ends);
    }
    for &e in own {
        draft.remove_edge(e).ok_or_else(|| absent(e.into()))?;
    }
    for e in draft.edges() {
        for v in e.geometry().ends {
            at.remove(&v);
        }
    }
    for v in at {
        draft.remove_vertex(v).ok_or_else(|| absent(v.into()))?;
    }
    Ok(())
}

/// The seam laid down `stops`, and the loops it joins written as one.
fn lay_between(
    draft: &mut Draft,
    g: FaceId,
    ball: &Ball,
    stops: &[Stop],
    zone: f64,
) -> Result<(), LocalDefect> {
    // The vertices the seam arrives and leaves at, one vertex but at a hole.
    let mut at: Vec<[VertexId; 2]> = Vec::new();
    for &(a, b, rim) in stops {
        at.push(if rim.is_some() {
            let v = vertex_at(draft, g, ball.seam(a), ALLOWANCE * zone)?;
            let w = if a == b {
                v
            } else {
                vertex_at(draft, g, ball.seam(b), ALLOWANCE * zone)?
            };
            [v, w]
        } else {
            let pole = VertexRecord::new(ball.seam(a));
            let v = draft.add_vertex(pole).map_err(LocalDefect::Full)?;
            [v, v]
        });
    }
    // The rims' uses now, in pieces at the seam.
    let face = draft.face(g).ok_or_else(|| absent(g.into()))?;
    let real: Vec<EdgeUse> = (face.record().loops.iter())
        .flat_map(|l| l.uses.iter().cloned())
        .collect();
    let mut loops =
        chains(real, |e| draft.edge(e).map(|e| e.geometry().ends)).ok_or(LocalDefect::Boundary)?;
    let at_rest = UseGeom::Point(Point2::new(0.0, 0.0));
    let mut seams = Vec::new();
    for (s, v) in stops.windows(2).zip(at.windows(2)) {
        let ([above, below], [up, down]) = (s, v) else {
            return Err(LocalDefect::Boundary);
        };
        let shape = ball
            .meridian(above.1, below.0)
            .ok_or(LocalDefect::Boundary)?;
        let geom = EdgeGeom::new(shape, [down[0], up[1]]);
        seams.push(draft.add_edge(geom).map_err(LocalDefect::Full)?);
    }
    let from = |draft: &Draft, uses: &[EdgeUse], v: VertexId| {
        uses.iter()
            .position(|u| start(draft, u).is_ok_and(|s| s == v))
    };
    // Down the seam, round what is met on the way by its one side, round the lower end, and back up
    // by the other side, round the upper end.
    let mut down = Vec::new();
    let mut back = Vec::new();
    for (i, (&(.., rim), &[v, w])) in stops.iter().zip(&at).enumerate() {
        let mut turn = if rim.is_some() {
            let (l, first) = (loops.iter().enumerate())
                .find_map(|(l, uses)| Some((l, from(draft, uses, v)?)))
                .ok_or(LocalDefect::Boundary)?;
            let mut uses = loops.remove(l);
            uses.rotate_left(first);
            uses
        } else {
            let shape = EdgeGeom::new(EdgeShape::Collapsed, [v, v]);
            let pole = draft.add_edge(shape).map_err(LocalDefect::Full)?;
            vec![EdgeUse::new(pole, Sense::Forward, at_rest.clone())]
        };
        let other = if v == w {
            Vec::new()
        } else {
            let cut = from(draft, &turn, w).ok_or(LocalDefect::Boundary)?;
            turn.split_off(cut)
        };
        let seam = |e: &EdgeId, sense| EdgeUse::new(*e, sense, at_rest.clone());
        if let Some(e) = i.checked_sub(1).and_then(|i| seams.get(i)) {
            down.push(seam(e, Sense::Reversed));
        }
        if i == 0 {
            back.push(turn);
        } else {
            down.extend(turn);
            back.push(other);
        }
        if let Some(e) = seams.get(i) {
            back.push(vec![seam(e, Sense::Forward)]);
        }
    }
    let mut uses = down;
    uses.extend(back.into_iter().rev().flatten());
    loops.insert(0, uses);
    draft
        .edit_face(g, |rec| {
            rec.loops = loops.into_iter().map(LoopRecord::new).collect();
        })
        .ok_or_else(|| absent(g.into()))
}

/// How far from a rim's vertex or arc a stop of the seam is still on it, in zones.
const ALLOWANCE: f64 = 0.5;

/// A place on a rim.
enum Place {
    /// A vertex of it.
    Vertex(VertexId),
    /// A point inside an edge of it, at this parameter.
    Inside(EdgeId, f64),
}

/// The place at `p` of the rims `uses`: a vertex that stands there, else the point of the nearest
/// arc, each to `within`. `None` where they do not come so near.
fn place_at<'u>(
    draft: &Draft,
    uses: impl IntoIterator<Item = &'u EdgeUse>,
    p: Point3,
    within: f64,
) -> Result<Option<Place>, LocalDefect> {
    let mut near: Option<(f64, EdgeId, f64)> = None;
    for u in uses {
        let edge = draft.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
        for v in edge.geometry().ends {
            let vertex = draft.vertex(v).ok_or_else(|| absent(v.into()))?;
            if (vertex.point() - p).length() <= within {
                return Ok(Some(Place::Vertex(v)));
            }
        }
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } = &edge.geometry().shape
        else {
            // a pole edge laid before this one
            continue;
        };
        let d = p - c.frame().origin();
        let (x, y) = (c.frame().x().as_vec(), c.frame().y().as_vec());
        let a = atan2(d.dot(y) * c.sense().sign(), d.dot(x));
        let t = interval.min() + (a - interval.min()).rem_euclid(core::f64::consts::TAU);
        let off = (c.point(t) - p).length();
        if t < interval.max() && near.is_none_or(|(o, ..)| off < o) {
            near = Some((off, u.edge, t));
        }
    }
    Ok(near
        .filter(|(off, ..)| *off <= within)
        .map(|(_, e, t)| Place::Inside(e, t)))
}

/// The vertex of face `g`'s rims at `p`: one that stands there, or a rim's arc cut at it.
fn vertex_at(
    draft: &mut Draft,
    g: FaceId,
    p: Point3,
    within: f64,
) -> Result<VertexId, LocalDefect> {
    let face = draft.face(g).ok_or_else(|| absent(g.into()))?;
    let uses = face.record().loops.iter().flat_map(|l| &l.uses);
    // the rims were read to run through `p`
    let place = place_at(draft, uses, p, within)?.ok_or(LocalDefect::Boundary)?;
    let (edge, t) = match place {
        Place::Vertex(v) => return Ok(v),
        Place::Inside(edge, t) => (edge, t),
    };
    match draft.split_edge(edge, t) {
        Ok((v, _)) => Ok(v),
        Err(SplitError::Full(t)) => Err(LocalDefect::Full(t)),
        Err(SplitError::Absent(a)) => Err(LocalDefect::Absent(a)),
        Err(_) => Err(LocalDefect::Boundary),
    }
}

#[cfg(test)]
mod tests;
