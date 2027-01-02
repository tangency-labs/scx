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
//!
//! **Rims of several circles (row `PF12021`).** A ball on a block's edge or corner has a rim of
//! arcs on two or three planes. When the walls move relative to the ball, the arcs' corners leave
//! the ball's poles and its seam, whether the ball moves too (a shell offsets both) or stays. No
//! axis suits all of the arcs, so none is looked for: the seam is laid again here too. Its poles
//! and its ends on such a rim, which bound nothing, are put between the rim's corners, in the order
//! they had ([`Loose`]), and joined away once the seam stands elsewhere. Which side of the rim a pole
//! is on is read where a great circle from the pole first meets it ([`side_of`]); the seam runs
//! down its meridian from the last place it meets one rim to the first where it meets the next
//! ([`stops`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::loop_chain::{Fork, closed_chains};
use scx_brep::op::Cx;
use scx_brep::record::{EdgeGeom, EdgeShape, EdgeUse, Fin, LoopRecord, UseGeom, VertexRecord};
use scx_brep::{
    Absent, Brep, Changes, Draft, Drafting, Edge, EdgeId, Entity, Face, FaceId, SplitError,
    VertexId, edge_within, ends_rounding, shortest_edge,
};
use scx_curve::{Circle, Curve};
use scx_num::budget::Budget;
use scx_num::cert::Recorded;
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{atan2, cos, hypot, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::tol::rounding_of_copies;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Sphere, Surface};

use crate::error::{LocalDefect, LocalError};
use crate::replace::{GapCause, ReplaceRefusal};
use crate::runs_on::Meter;

/// Why no seam can be laid on a ball, read from its rims before anything is changed ([`read`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Unlaid {
    /// A pole of the ball lies on a rim, which this edge is part of, or so near it that its side
    /// is not told.
    PoleOnRim(EdgeId),
    /// Too little of this edge is left to be one: where the seam or a pole would cut it, or beside a
    /// corner that goes to the pole.
    Short(EdgeId),
    /// The face is no ball, or its rims are not circles apart from each other.
    Rims,
}

/// The balls of a replacement whose seams are laid again, with an index of the edges that go.
#[derive(Clone, Debug, Default)]
pub(crate) struct Balls {
    pub(crate) of: BTreeMap<FaceId, Lifted>,
    /// Each seam and pole edge that goes, with whether its ball has a rim of several circles.
    own: BTreeMap<EdgeId, bool>,
    /// The edges of their rims.
    arcs: BTreeSet<EdgeId>,
}

impl Balls {
    pub(crate) fn insert(&mut self, face: FaceId, ball: Lifted) {
        self.own.extend(ball.own.iter().map(|&e| (e, ball.broken)));
        self.arcs.extend(ball.arcs.iter().copied());
        self.of.insert(face, ball);
    }

    /// The refusal of an arc whose ends passed each other, where it is an edge of a rim of one of them:
    /// nothing is left of it between the rim's corners, and the gap at the rim does not close. Were the
    /// seam still to be placed, the gap at the seam would be found first, with the same name.
    pub(crate) fn passed(&self, body: &Brep, why: ReplaceRefusal) -> ReplaceRefusal {
        match why {
            ReplaceRefusal::EndsPassed { edge } if self.arcs.contains(&edge) => {
                let faces = body.edge(edge).into_iter().flat_map(Edge::fins);
                let faces = faces.map(|f| f.face).collect();
                crate::replace::gap(faces, GapCause::EdgeVanishes { edge })
            }
            why => why,
        }
    }

    /// Whether `e` is a seam or a pole edge of one of them.
    pub(crate) fn has(&self, e: EdgeId) -> bool {
        self.own.contains_key(&e)
    }

    /// Whether `e` is one of a ball with a rim of several circles.
    pub(crate) fn has_on_arcs(&self, e: EdgeId) -> bool {
        self.own.get(&e) == Some(&true)
    }
}

/// A kept ball whose seam is laid again on its moved rims.
#[derive(Clone, Debug)]
pub(crate) struct Lifted {
    /// The seam and pole edges it had.
    pub(crate) own: BTreeSet<EdgeId>,
    /// The edges of its rims.
    arcs: BTreeSet<EdgeId>,
    /// Each rim's edges, with the ball's farthest point on the face's side of it. A wall round the
    /// axis of a rim meets the ball on both sides of it, as near on the one as on the other; the
    /// ball's corners say nothing of the side where they all lie on the rim, as they do with its
    /// poles there.
    pub(crate) sides: Vec<(BTreeSet<EdgeId>, Point3)>,
    /// Whether a rim of it has several circles.
    pub(crate) broken: bool,
    /// The runs of vertices on such rims at which only the seam or a pole ended.
    pub(crate) loose: Vec<Loose>,
}

/// Vertices one after the other inside an arc of a rim, where nothing but the ball's own seam and
/// poles ended: no corner of the body, so they have no place of their own once the arc moves.
#[derive(Clone, Debug)]
pub(crate) struct Loose {
    /// The corners the arc runs between, in the direction of the face's loop.
    pub(crate) ends: [VertexId; 2],
    /// Where those stood.
    was: [Point3; 2],
    /// The vertices from the first to the second.
    pub(crate) at: Vec<VertexId>,
    /// The axis of the arc's circle, which it runs counter-clockwise about, and its angle.
    axis: Vec3,
    run: f64,
    /// The ball's centre before the move and after it.
    centre: [Point3; 2],
}

impl Loose {
    /// The places of [`Self::at`] at even steps between the corners' places after the move, `now`.
    /// Where the corners passed each other the steps go backwards, and the arcs between are read as
    /// passed like any other.
    pub(crate) fn places(
        &self,
        now: impl Fn(VertexId) -> Option<Point3>,
    ) -> Option<Vec<(VertexId, Point3)>> {
        let [a, b] = [now(self.ends[0])?, now(self.ends[1])?];
        let n = self.axis;
        // the way each corner went round the axis, less than half a turn
        let went = |from: Point3, to: Point3| {
            let flat = |v: Vec3| v - n * v.dot(n);
            let (u, w) = (flat(from - self.centre[0]), flat(to - self.centre[1]));
            atan2(n.dot(u.cross(w)), u.dot(w))
        };
        let run = self.run + went(self.was[1], b) - went(self.was[0], a);
        let mid = self.centre[1] + n * (a - self.centre[1]).dot(n);
        let x = a - mid;
        let y = n.cross(x);
        let steps = (self.at.len() + 1) as f64;
        let place = |i: usize| {
            let t = run * (i + 1) as f64 / steps;
            mid + x * cos(t) + y * sin(t)
        };
        Some((self.at.iter().enumerate().map(|(i, &v)| (v, place(i)))).collect())
    }
}

/// The seam and pole edges of the ball `face`, to be laid again ([`write`]), when the faces
/// that `new` gives a surface move a rim of it that runs round another axis than the ball's, or one
/// of several circles relative to the ball ([`shifted`]).
/// `None` where it keeps its seam: no rim moves, every one that does is a parallel, a rim is
/// no circle, before the move or after it, or a wall beside it is itself a moved ball. So too a ball
/// that moves itself and has no rim of several circles, and one with such a rim whose seam and poles
/// stand to its arcs after the move as before it ([`keeps`]): its vertices are placed where its faces
/// meet, as any others are. A face that is no ball is told from its surface alone.
///
/// # Errors
///
/// [`LocalError::Stopped`]; the budget's exhaustion. Every use and edge read is paid for first.
pub(crate) fn lifted<'s>(
    body: &Brep,
    face: Face<'_>,
    new: impl Fn(FaceId) -> Option<&'s Surface>,
    res: Resolution,
    meter: &mut Meter<'_>,
) -> Result<Option<Lifted>, LocalError> {
    let onto = |u: &EdgeUse| {
        let mut others = body.edge(u.edge)?.fins().map(|f| f.face);
        others.find_map(|f| (f != face.id()).then(|| new(f)).flatten())
    };
    let Some(found) = lifting(body, face, onto, &new, false, res, meter)? else {
        return Ok(None);
    };
    if found.lifted.broken && keeps(body, face.id(), &found, &new, res, meter)? {
        return Ok(None);
    }
    Ok(Some(found.lifted))
}

/// As [`lifted`], for rims moved onto the surfaces `onto` gives their edges: planes, balls, and
/// cylinders and cones whose axis runs through the ball's centre. A ball with a rim of several circles
/// keeps its seam.
///
/// # Errors
///
/// As [`lifted`].
pub(crate) fn lifted_onto<'s>(
    body: &Brep,
    face: Face<'_>,
    onto: impl Fn(&EdgeUse) -> Option<&'s Surface>,
    res: Resolution,
    meter: &mut Meter<'_>,
) -> Result<Option<Lifted>, LocalError> {
    let found = lifting(body, face, onto, &|_| None, true, res, meter)?;
    Ok(found.map(|found| found.lifted))
}

/// A ball that [`lifted`] may lift, with what [`keeps`] reads.
struct Lifting {
    lifted: Lifted,
    /// The ball before the move and after it.
    balls: [Ball; 2],
    /// Its rims.
    rims: Vec<Vec<EdgeUse>>,
}

/// What [`lifted`] finds before it asks whether the seam may stay, and what [`lifted_onto`] gives
/// (`mated`).
fn lifting<'s>(
    body: &Brep,
    face: Face<'_>,
    onto: impl Fn(&EdgeUse) -> Option<&'s Surface>,
    new: &impl Fn(FaceId) -> Option<&'s Surface>,
    mated: bool,
    res: Resolution,
    meter: &mut Meter<'_>,
) -> Result<Option<Lifting>, LocalError> {
    #[cfg(test)]
    tests::asked(face.id(), meter.parts().1);
    // any other face is told by its kind, and pays nothing
    if !matches!(face.surface(), Surface::Sphere(_)) {
        return Ok(None);
    }
    let mut own = BTreeSet::new();
    let mut real = Vec::new();
    // each use is read a fixed number of times, and each edge at its ends once
    for u in face.record().loops.iter().flat_map(|l| &l.uses) {
        meter.spend(1)?;
        let Some(edge) = body.edge(u.edge) else {
            return Ok(None);
        };
        meter.spend(edge.fins().len())?;
        match goes(edge.geometry(), edge.fins(), |f| f == face.id()) {
            Some(true) => {
                own.insert(u.edge);
            }
            Some(false) => real.push((u.clone(), onto(u))),
            None => return Ok(None),
        }
        // (a mated ball's rims are not asked what else ends on them)
        let ends = edge.geometry().ends.into_iter().filter(|_| !mated);
        for v in ends.filter_map(|v| body.vertex(v)) {
            for _ in v.edges() {
                meter.spend(1)?;
            }
        }
    }
    Ok(leaning(body, face, own, &real, new, mated, res.zone().mm()))
}

/// [`lifting`], from the ball's `own` edges and its uses `real`, each with the surface it moves onto.
// perf: reads each use and each edge at its ends a fixed number of times, which [`lifting`] has paid for
fn leaning<'s>(
    body: &Brep,
    face: Face<'_>,
    own: BTreeSet<EdgeId>,
    real: &[(EdgeUse, Option<&'s Surface>)],
    new: &impl Fn(FaceId) -> Option<&'s Surface>,
    mated: bool,
    zone: f64,
) -> Option<Lifting> {
    let Surface::Sphere(sphere) = face.surface() else {
        return None;
    };
    let ball = Ball::of(sphere)?;
    // the same ball about the same axes, of another radius or elsewhere
    let to = match new(face.id()) {
        None => None,
        Some(Surface::Sphere(s)) => {
            let to = Ball::of(s)?;
            let same = |a, b| scx_num::tol::are_parallel(a, b, PARALLEL_ANGLE_RAD);
            if !same(to.z, ball.z)
                || !same(to.x, ball.x)
                || to.z.dot(ball.z) < 0.0
                || to.x.dot(ball.x) < 0.0
            {
                return None;
            }
            Some(to)
        }
        Some(_) => return None,
    };
    let now = &to.unwrap_or(ball);
    let mut leans = false;
    let mut broken = false;
    let mut loose = Vec::new();
    let mut sides = Vec::new();
    let onto: BTreeMap<EdgeId, &Surface> = (real.iter())
        .filter_map(|(u, to)| Some((u.edge, (*to)?)))
        .collect();
    let real: Vec<EdgeUse> = real.iter().map(|(u, _)| u.clone()).collect();
    let ends = |e: EdgeId| body.edge(e).map(|e| e.geometry().ends);
    let rims = chains(&real, ends)?;
    for chain in &rims {
        let geom = |e| body.edge(e).map(Edge::geometry);
        let Some((_, about)) = rim_of(chain, geom, zone) else {
            if mated {
                return None;
            }
            broken = true;
            leans |= shifted(body, face.id(), chain, [&ball, now], new, zone)?;
            loose.extend(loose_on(body, chain, &own, [ball.centre, now.centre])?);
            continue;
        };
        sides.push((
            chain.iter().map(|u| u.edge).collect(),
            ball.centre + about * (ball.sign * ball.r),
        ));
        let mut to: Option<&Surface> = None;
        let mut moved = 0;
        for u in chain {
            let Some(&s) = onto.get(&u.edge) else {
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
            Surface::Cylinder(c) => now.through(c.frame(), zone)?,
            Surface::Cone(c) => now.through(c.frame(), zone)?,
            Surface::Sphere(s) if mated => {
                let d = s.frame().origin() - now.centre;
                let far = d.length();
                (far > zone).then(|| d * (1.0 / far))?
            }
            _ => return None,
        };
        // a ball that moves with whole circles for rims keeps the seam it is given elsewhere
        // (`shell_seams`, [`super::poles`])
        leans |= new(face.id()).is_none()
            && !scx_num::tol::are_parallel(axis, ball.z, PARALLEL_ANGLE_RAD);
    }
    leans.then_some(Lifting {
        lifted: Lifted {
            own,
            arcs: real.iter().map(|u| u.edge).collect(),
            sides,
            broken,
            loose,
        },
        balls: [ball, *now],
        rims,
    })
}

/// Whether the seam and the poles of a ball with a rim of several circles stand to its arcs after the
/// move as they did before: the seam's meridian crosses the same arcs in the same order and the same
/// way, each between the arc's corners, and the poles are on the sides they were on. Nothing of the
/// seam has to go elsewhere then, and it is not laid again.
///
/// Read from the surfaces alone, before anything is placed. The arcs lie on the walls' new circles
/// ([`height`]) and end where those of two arcs meet on the ball, on the side they met on. `false`
/// where a pole comes to a rim ([`through`]) or a corner to within a zone of the seam; for a seam or a
/// pole that ends at a corner; and where the arcs are not known: a wall whose circle is not known, or an arc that is passed.
fn keeps<'s>(
    body: &Brep,
    g: FaceId,
    found: &Lifting,
    new: &impl Fn(FaceId) -> Option<&'s Surface>,
    res: Resolution,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let [was, now] = &found.balls;
    let own = &found.lifted.own;
    // the seam's ends on the rims, none of them at a pole or a corner
    meter.spend(own.len())?;
    let mut ends = 0;
    for &e in own {
        let Some(edge) = body.edge(e) else {
            return Ok(false);
        };
        let pole = matches!(edge.geometry().shape, EdgeShape::Collapsed);
        let at = edge.geometry().ends;
        for v in at.iter().take(if pole { 1 } else { 2 }) {
            let mut on = 0;
            for e in body
                .vertex(*v)
                .into_iter()
                .flat_map(scx_brep::Vertex::edges)
            {
                meter.spend(1)?;
                on += usize::from(!own.contains(&e.id()));
            }
            match on {
                0 => {}
                2 if !pole => ends += 1,
                _ => return Ok(false),
            }
        }
    }
    let loose: BTreeSet<VertexId> = (found.lifted.loose.iter())
        .flat_map(|l| l.at.iter().copied())
        .collect();
    let (mut before, mut after) = (Vec::new(), Vec::new());
    // the whole circles with a corner, whose place on them is not read
    let mut cornered = BTreeSet::new();
    for chain in &found.rims {
        meter.spend(chain.len())?;
        let Some((a, b)) = ring(body, g, chain, &loose, [was, now], new, res) else {
            return Ok(false);
        };
        let corners = (chain.iter())
            .filter_map(|u| body.edge(u.edge))
            .any(|e| e.geometry().ends.iter().any(|v| !loose.contains(v)));
        if a.len() == 1 && corners {
            cornered.insert(before.len());
        }
        before.extend(a);
        after.extend(b);
    }
    let (on, least) = (on_pole(now, res), told(now, res));
    for z in [now.z, -now.z] {
        meter.spend(after.len())?;
        if through(&after, now.centre + z * now.r, at_pole(now, res)) {
            return Ok(false);
        }
    }
    // Without a seam nothing hangs on its meridian: both poles have to stay off the face. With one that
    // meets no rim, both are on it.
    let same = |held: bool, meter: &mut Meter<'_>| -> Result<bool, LocalError> {
        for z in [now.z, -now.z] {
            if side_by_arcs(&after, now, z, [on, least], meter)? != Some(held) {
                return Ok(false);
            }
        }
        Ok(true)
    };
    if own.is_empty() {
        return same(false, meter);
    }
    let (Some(a), Some(b)) = (
        crossings(&before, was, 0.0, meter)?,
        crossings(&after, now, least, meter)?,
    ) else {
        return Ok(false);
    };
    if a.len() != ends || a != b || a.iter().any(|(i, _)| cornered.contains(i)) {
        return Ok(false);
    }
    if a.is_empty() {
        return same(true, meter);
    }
    Ok(true)
}

/// The arcs of the closed chain `chain` of ball `g` before the move and after it, the pieces between
/// vertices of `loose` as one. `None` where they do not go over into each other: a circle not known, a
/// corner of two walls that cut it in one circle where the ball itself moves, a corner that is gone, or
/// an arc its corners pass.
fn ring<'s>(
    body: &Brep,
    g: FaceId,
    chain: &[EdgeUse],
    loose: &BTreeSet<VertexId>,
    [was, now]: [&Ball; 2],
    new: &impl Fn(FaceId) -> Option<&'s Surface>,
    res: Resolution,
) -> Option<(Vec<Arc>, Vec<Arc>)> {
    let mut parts: Vec<(Arc, Cut)> = Vec::new();
    for u in chain {
        let edge = body.edge(u.edge)?;
        let arc = Arc::of(edge.geometry(), u.sense, was)?;
        let wall = edge.fins().map(|f| f.face).find(|&f| f != g)?;
        let wall = new(wall).or_else(|| Some(body.face(wall)?.surface()))?;
        let (_, cut) = height(wall, now, res.zone().mm())?;
        let cut = cut?.towards(wall, &arc);
        let [a, b] = edge.geometry().ends;
        let from = if u.sense == Sense::Forward { a } else { b };
        match parts.last_mut() {
            Some((last, _)) if loose.contains(&from) => last.run_on(&arc),
            _ => parts.push((arc, cut)),
        }
    }
    let [a, b] = body.edge(chain.first()?.edge)?.geometry().ends;
    let from = if chain.first()?.sense == Sense::Forward {
        a
    } else {
        b
    };
    if loose.contains(&from) && parts.len() > 1 {
        let (first, _) = parts.remove(0);
        parts.last_mut()?.0.run_on(&first);
    }
    // Up to a thousandth of the zone it is rounding like that of any place, which [`told`] gives way for:
    // what stands off by the zone exactly stays told.
    let more = |by: f64| if by > 1e-3 * res.zone().mm() { by } else { 0.0 };
    let n = parts.len();
    if n == 1 {
        // a whole circle with one corner or none
        let (arc, cut) = parts.pop()?;
        let on = Arc::moved(now, &cut, arc.start(), core::f64::consts::TAU)?;
        let loose = more(on.loose);
        return Some((vec![arc], vec![Arc { loose, ..on }]));
    }
    // Where each arc starts after the move, and how far from there it may start by rounding.
    let mut starts: Vec<(Point3, f64)> = Vec::new();
    for (i, (arc, to)) in parts.iter().enumerate() {
        let (last, to_last) = parts.get((i + n - 1) % n)?;
        let old = arc.start() - was.centre;
        if to_last.n.cross(to.n).length() <= PARALLEL_ANGLE_RAD {
            // A vertex that only divides an arc goes straight out to the arc's new circle, where the
            // place on it nearest the old one is.
            let zone = res.zone().mm();
            let same = |a: &Cut, b: &Cut| {
                (a.h - b.h).abs() <= zone && (a.q - b.q).abs() <= zone + a.loose + b.loose
            };
            let one =
                to_last.n.dot(to.n) > 0.0 && same(to, to_last) && same(&last.cut(), &arc.cut());
            let out = old - to.n * old.dot(to.n);
            if !one || (was.centre - now.centre).length() > zone || out.length() == 0.0 {
                return None;
            }
            let at = now.centre + to.n * to.h + out * (to.q / out.length());
            starts.push((at, to.loose));
            continue;
        }
        starts.push(corner([to_last, to], now, old)?);
    }
    let mut out = Vec::new();
    for (i, (arc, cut)) in parts.iter().enumerate() {
        let ((from, by), (to, by_to)) = (*starts.get(i)?, *starts.get((i + 1) % n)?);
        // the way each corner went round the axis, less than half a turn
        let went = |old: Point3, p: Point3| {
            let flat = |v: Vec3| v - arc.n * v.dot(arc.n);
            let (u, w) = (flat(old - was.centre), flat(p - now.centre));
            atan2(arc.n.dot(u.cross(w)), u.dot(w)) * was.sign
        };
        let run = arc.interval.length() + went(arc.end(), to) - went(arc.start(), from);
        if run <= 0.0 || run >= core::f64::consts::TAU {
            return None;
        }
        let on = Arc::moved(now, cut, from, run)?;
        out.push(Arc {
            loose: more(on.loose.max(by).max(by_to)),
            ..on
        });
    }
    Some((parts.into_iter().map(|(a, _)| a).collect(), out))
}

/// Where two circles of `ball`, each with its axis, meet on the side of the plane of their axes that
/// `old` is on, seen from the centre, and how far off that may be by rounding; `None` where they do not
/// meet.
///
/// Read on the smaller of the two: the other's plane cuts it in a chord, whose half is read off its
/// radius. Off the ball's radius and the heights it would lose all of a small circle's size.
fn corner([c1, c2]: [&Cut; 2], ball: &Ball, old: Vec3) -> Option<(Point3, f64)> {
    let across = c1.n.cross(c2.n);
    let (c, d) = (c1.n.dot(c2.n), across.length());
    let (a, b) = if c2.q <= c1.q { (c2, c1) } else { (c1, c2) };
    // how far the chord is from the circle's centre
    let e = (b.h - c * a.h) / d;
    let side = old.dot(across);
    if a.q <= e.abs() || side == 0.0 {
        return None;
    }
    let half = |q: f64, e: f64| ((q - e).max(0.0) * (q + e)).sqrt();
    let chord = half(a.q, e.abs());
    let by = (a.by + b.by) / d;
    let most = half(a.q + a.loose, (e.abs() - by).max(0.0));
    let least = half((a.q - a.loose).max(0.0), e.abs() + by);
    let at =
        ball.centre + a.n * a.h + (b.n - a.n * c) * (e / d) + across * (chord.copysign(side) / d);
    Some((at, (most - chord).max(chord - least) + by + a.loose))
}

/// Which arcs the seam's meridian crosses from the ball's upper pole to its lower, each with whether
/// it goes over to the face's side there. `None` where an arc's end is nearer the meridian than
/// `least`, or the meridian only touches an arc's circle, to that, each with what the arc's own place
/// may be off ([`Arc::loose`]).
fn crossings(
    arcs: &[Arc],
    ball: &Ball,
    least: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<Vec<(usize, bool)>>, LocalError> {
    use core::f64::consts::PI;
    let across = ball.z.cross(ball.x);
    let mut all = Vec::new();
    for (i, arc) in arcs.iter().enumerate() {
        meter.spend(1)?;
        let least = least + arc.loose;
        let beside = |p: Point3| {
            // the pole itself is nearest where the point lies past it
            let d = p - ball.centre;
            let (x, s) = (d.dot(ball.x), d.dot(across));
            if x > 0.0 { s.abs() } else { hypot(x, s) }
        };
        let ends = [arc.start(), arc.end()].map(beside);
        if !arc.whole() && ends.iter().any(|d| *d < least) {
            return Ok(None);
        }
        let (nz, nx) = (arc.n.dot(ball.z), arc.n.dot(ball.x));
        let (over, half) = arc.chord(ball, [nz, nx], arc.n.dot(across));
        // where the two come nearest; the other half of the meridian's circle is no part of it
        let near = if arc.h < 0.0 {
            atan2(-nx, -nz)
        } else {
            atan2(nx, nz)
        };
        if over.abs() <= least && (near >= 0.0 || ball.r * hypot(nz, nx) <= least) {
            return Ok(None);
        }
        if over < 0.0 {
            continue;
        }
        for (a, into) in [(atan2(nx, nz) - half, true), (atan2(nx, nz) + half, false)] {
            let a = a.rem_euclid(core::f64::consts::TAU);
            if a < PI && arc.runs_past(ball.seam(a)) {
                all.push((a, i, into));
            }
        }
    }
    all.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(Some(
        all.into_iter().map(|(_, i, into)| (i, into)).collect(),
    ))
}

/// Whether the walls `new` gives surfaces, or the ball's own move from the first of `balls` to the
/// second, move an arc of the rim `chain` of ball `g` over the ball by more than the zone, its
/// circle no longer the image of the one it was. `None` where an arc is no circle, or its circle
/// afterwards is not about the same direction, or not known.
fn shifted<'s>(
    body: &Brep,
    g: FaceId,
    chain: &[EdgeUse],
    [was, now]: [&Ball; 2],
    new: &impl Fn(FaceId) -> Option<&'s Surface>,
    zone: f64,
) -> Option<bool> {
    let mut moves = false;
    for u in chain {
        let edge = body.edge(u.edge)?;
        let arc = Arc::of(edge.geometry(), u.sense, was)?;
        let wall = edge.fins().map(|f| f.face).find(|&f| f != g);
        let wall = wall.and_then(|f| new(f).or_else(|| Some(body.face(f)?.surface())));
        let wall = wall?;
        let (axis, cut) = height(wall, now, zone)?;
        if !scx_num::tol::are_parallel(axis, arc.n, PARALLEL_ANGLE_RAD) {
            return None;
        }
        // Told by the circles' angles from the axis and the axis's own turn, over the ball: the heights of two small circles are
        // the same to rounding, whatever their radii.
        moves |= cut.is_some_and(|cut| {
            let (to, from) = (cut.towards(wall, &arc), arc.cut());
            let by = (atan2(to.q, to.h) - atan2(from.q, from.h)).abs();
            (by + to.n.cross(from.n).length()) * now.r > zone
        });
    }
    Some(moves)
}

/// A circle a wall cuts a ball in, about a known axis.
#[derive(Clone, Copy, Debug)]
struct Cut {
    /// Its axis.
    n: Vec3,
    /// How high it is over the ball's centre along the axis.
    h: f64,
    /// Its radius. Near a pole of the axis the height is the ball's radius to rounding, and tells
    /// nothing of this.
    q: f64,
    /// How far the height may be off, and the radius or the circle's place.
    by: f64,
    loose: f64,
}

impl Cut {
    /// With its axis and its height along the one of `arc`, which goes to it by the move: signed for a
    /// plane, for a round wall on the side of the centre the arc was.
    fn towards(self, wall: &Surface, arc: &Arc) -> Self {
        let along = self.n.dot(arc.n).signum();
        let h = match wall {
            Surface::Plane(_) => self.h * along,
            _ => self.h.copysign(arc.h),
        };
        let n = self.n * along;
        Self { n, h, ..self }
    }
}

/// The axis of the circle in which `wall` cuts `ball`, and the circle: its height signed for
/// a plane, for a cylinder on either side alike, `None` for a wall round an axis of the ball, which may
/// move over it or not. `None` where the wall cuts it in no such circle.
///
/// A cylinder gives the circle's radius itself. A plane gives the height, and the radius is off by as much
/// as the height's rounding makes it. A cylinder's axis may pass the centre by up to the zone, and the
/// circle is off by that.
fn height(wall: &Surface, ball: &Ball, zone: f64) -> Option<(Vec3, Option<Cut>)> {
    Some(match wall {
        Surface::Plane(p) => {
            let z = p.frame().z().as_vec();
            let d = p.frame().origin() - ball.centre;
            let h = d.dot(z);
            let half = |h: f64| ((ball.r - h).max(0.0) * (ball.r + h)).sqrt();
            let (q, size) = (half(h.abs()), ball.centre.to_vec().length() + ball.r);
            let by = rounding_of_copies(size + d.length()).mm();
            let loose = (half((h.abs() - by).max(0.0)) - q).max(q - half(h.abs() + by));
            (
                z,
                Some(Cut {
                    n: z,
                    h,
                    q,
                    by,
                    loose,
                }),
            )
        }
        Surface::Cylinder(c) => {
            let (r, q) = (ball.r, c.radius().mm());
            let z = ball.through(c.frame(), zone)?;
            let h = ((r - q) * (r + q)).max(0.0).sqrt();
            let d = ball.centre - c.frame().origin();
            let loose = (d - z * d.dot(z)).length();
            let wide = (2.0 * q + loose) * loose;
            let by = rounding_of_copies(r).mm() + (wide / h).min(wide.sqrt());
            (
                z,
                Some(Cut {
                    n: z,
                    h,
                    q,
                    by,
                    loose,
                }),
            )
        }
        Surface::Cone(c) => (ball.through(c.frame(), zone)?, None),
        Surface::Torus(t) => (ball.through(t.frame(), zone)?, None),
        _ => return None,
    })
}

/// The vertices inside the arcs of the rim `chain`, a closed chain on several circles, at which only
/// edges of `own` end besides the rim's: the seam's ends and the poles that no corner stands at.
fn loose_on(
    body: &Brep,
    chain: &[EdgeUse],
    own: &BTreeSet<EdgeId>,
    centre: [Point3; 2],
) -> Option<Vec<Loose>> {
    let from = |u: &EdgeUse| -> Option<VertexId> {
        let [a, b] = body.edge(u.edge)?.geometry().ends;
        Some(if u.sense == Sense::Forward { a } else { b })
    };
    let is_loose = |v: VertexId| -> Option<bool> {
        let (mut on, mut left) = (0, false);
        for e in body.vertex(v)?.edges() {
            if own.contains(&e.id()) {
                left = true;
            } else {
                on += 1;
            }
        }
        Some(left && on == 2)
    };
    let starts: Vec<VertexId> = chain.iter().map(from).collect::<Option<_>>()?;
    let kept: Vec<usize> = (0..chain.len())
        .filter_map(|i| match is_loose(*starts.get(i)?) {
            Some(false) => Some(Some(i)),
            Some(true) => None,
            None => Some(None),
        })
        .collect::<Option<_>>()?;
    let n = chain.len();
    let mut out = Vec::new();
    for (k, &i) in kept.iter().enumerate() {
        let next = kept.get(k + 1).copied().unwrap_or(kept.first()? + n);
        if next == i + 1 {
            continue;
        }
        let mut axis = None;
        let mut run = 0.0;
        for j in i..next {
            let u = chain.get(j % n)?;
            let EdgeShape::Curve {
                curve: Curve::Circle(c),
                interval,
            } = &body.edge(u.edge)?.geometry().shape
            else {
                return None;
            };
            let z = c.frame().z().as_vec() * (c.sense().sign() * u.sense.sign());
            // one circle all the way: a corner of two circles that only the seam marks is none
            if axis.is_some_and(|a: Vec3| (a - z).length() > PARALLEL_ANGLE_RAD) {
                return None;
            }
            axis = Some(z);
            run += interval.length();
        }
        let at: Vec<VertexId> = (i + 1..next)
            .map(|j| starts.get(j % n).copied())
            .collect::<Option<_>>()?;
        let ends = [*starts.get(i)?, *starts.get(next % n)?];
        out.push(Loose {
            ends,
            was: [body.vertex(ends[0])?.point(), body.vertex(ends[1])?.point()],
            at,
            axis: axis?,
            run,
            centre,
        });
    }
    Some(out)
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
pub(crate) fn goes(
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
#[derive(Clone, Copy)]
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
        let r = Length::from_mm(self.r);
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
    uses: &[EdgeUse],
    ends: impl Fn(EdgeId) -> Option<[VertexId; 2]>,
) -> Option<Vec<Vec<EdgeUse>>> {
    let run = |u: &EdgeUse| {
        ends(u.edge).map(|[a, b]| match u.sense {
            Sense::Forward => [a, b],
            Sense::Reversed => [b, a],
        })
    };
    let runs: Vec<[VertexId; 2]> = uses.iter().map(run).collect::<Option<_>>()?;
    let mut starts = BTreeSet::new();
    if !runs.iter().all(|r| starts.insert(r[0])) {
        return None;
    }
    let chains = closed_chains(&runs, Fork::First)?.into_iter();
    Some(
        chains
            .map(|c| c.iter().filter_map(|&i| uses.get(i)).cloned().collect())
            .collect(),
    )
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

/// One rim of the face: its uses in order.
struct Rim {
    uses: Vec<EdgeUse>,
    /// Whether it leaves the ball's upper and lower pole on the face's side.
    holds: [bool; 2],
    /// Whether it is one circle.
    whole: bool,
    /// Where the seam's meridian meets it, from the upper pole, in rising order.
    meets: Vec<f64>,
    /// The place on it that each pole it runs through is, upper and lower.
    at_pole: [Option<Place>; 2],
}

/// An arc of a rim: the plane of its circle, the face on the side `n . (p - centre) > h` beside it.
#[derive(Clone, Copy)]
struct Arc {
    n: Vec3,
    h: f64,
    circle: Circle,
    interval: Extent1d,
    /// Whether the rim runs along it with its parameter.
    along: bool,
    /// How far its circle and its ends may be from where they are, where they are worked out from walls
    /// ([`Cut`]); none for an edge's own circle.
    loose: f64,
}

impl Arc {
    /// The arc of an edge used with `sense` in a face on `ball`; `None` where it is no circle.
    fn of(geom: &EdgeGeom, sense: Sense, ball: &Ball) -> Option<Self> {
        let EdgeShape::Curve {
            curve: Curve::Circle(circle),
            interval,
        } = &geom.shape
        else {
            return None;
        };
        // The face lies to the left of its loops seen against its normal, the ball's outward one
        // for a forward sphere.
        let sign = circle.sense().sign() * sense.sign() * ball.sign;
        let n = circle.frame().z().as_vec() * sign;
        Some(Self {
            n,
            h: (circle.frame().origin() - ball.centre).dot(n),
            circle: *circle,
            interval: *interval,
            along: sense == Sense::Forward,
            loose: 0.0,
        })
    }

    fn ends(&self) -> [Point3; 2] {
        [self.interval.min(), self.interval.max()].map(|t| self.circle.point(t))
    }

    /// Where the rim runs onto it.
    fn start(&self) -> Point3 {
        let [a, b] = self.ends();
        if self.along { a } else { b }
    }

    /// Where the rim runs off it.
    fn end(&self) -> Point3 {
        let [a, b] = self.ends();
        if self.along { b } else { a }
    }

    /// Whether it is its circle all round.
    fn whole(&self) -> bool {
        self.interval.length() >= core::f64::consts::TAU - PARALLEL_ANGLE_RAD
    }

    /// This arc run on over `next`, which goes on from its end round the same circle.
    fn run_on(&mut self, next: &Self) {
        let (a, b, by) = (
            self.interval.min(),
            self.interval.max(),
            next.interval.length(),
        );
        let on = if self.along {
            Extent1d::new(a, b + by)
        } else {
            Extent1d::new(a - by, b)
        };
        self.interval = on.unwrap_or(self.interval);
    }

    /// The arc on the circle `cut` of `ball`, along its edge, `run` long from `from`.
    fn moved(ball: &Ball, cut: &Cut, from: Point3, run: f64) -> Option<Self> {
        let about = cut.n * ball.sign;
        let centre = ball.centre + cut.n * cut.h;
        let out = from - centre;
        let frame = Frame::new(centre, about, out - about * out.dot(about))?;
        Some(Self {
            n: cut.n,
            h: cut.h,
            circle: Circle::new(frame, Length::from_mm(cut.q), Sense::Forward).ok()?,
            interval: Extent1d::new(0.0, run)?,
            along: true,
            loose: cut.loose,
        })
    }

    /// Its circle.
    fn cut(&self) -> Cut {
        Cut {
            n: self.n,
            h: self.h,
            q: self.circle.radius().mm(),
            by: 0.0,
            loose: self.loose,
        }
    }

    /// How a great circle of `ball` meets the arc's circle, `n` the arc's axis in two directions of its
    /// plane and `t` square to it: how far it goes over it along the ball, less than nothing where it
    /// stays short of it, and the half of the angle it has inside it, none there.
    ///
    /// Read from the circle's radius and `t`. The height and the length of `n` are the ball's radius and
    /// one to rounding for a small circle, and lose both.
    fn chord(&self, ball: &Ball, [nz, nx]: [f64; 2], t: f64) -> (f64, f64) {
        let (q, off) = (self.circle.radius().mm(), ball.r * t.abs());
        let over = ball.r * (atan2(q, self.h.abs()) - atan2(t.abs(), hypot(nz, nx)));
        let half = atan2(((q - off).max(0.0) * (q + off)).sqrt(), self.h);
        (over, half)
    }

    /// Its point nearest `p`.
    fn foot(&self, p: Point3) -> Point3 {
        if self.runs_past(p) {
            return self.circle.point(self.angle(p));
        }
        let [a, b] = self.ends();
        if (a - p).length() <= (b - p).length() {
            a
        } else {
            b
        }
    }

    /// How far `p` is from it.
    fn distance(&self, p: Point3) -> f64 {
        (self.foot(p) - p).length()
    }

    /// The parameter of its circle's point nearest `p`.
    fn angle(&self, p: Point3) -> f64 {
        let d = p - self.circle.frame().origin();
        let (x, y) = (self.circle.frame().x(), self.circle.frame().y());
        atan2(
            d.dot(y.as_vec()) * self.circle.sense().sign(),
            d.dot(x.as_vec()),
        )
    }

    /// Whether the circle's point nearest `p` is between its ends.
    fn runs_past(&self, p: Point3) -> bool {
        let past = (self.angle(p) - self.interval.min()).rem_euclid(core::f64::consts::TAU);
        past <= self.interval.length()
    }

    /// Whether `p`, a point of the circle, is on the arc or within `tol` of an end of it.
    fn holds(&self, p: Point3, tol: f64) -> bool {
        if self.ends().iter().any(|e| (*e - p).length() <= tol) {
            return true;
        }
        self.runs_past(p)
    }
}

/// Half a great circle of a ball, from the pole in the direction `z` through `x`.
#[derive(Clone, Copy)]
struct Half {
    z: Vec3,
    x: Vec3,
}

impl Half {
    /// The direction at `a` from its start.
    fn at(&self, a: f64) -> Vec3 {
        self.z * cos(a) + self.x * sin(a)
    }

    /// Where it meets `arc` on `ball`, each to `tol`: the angles from its start, two at most. One
    /// that lies along the arc meets it at the ends of what they share.
    fn meets(&self, arc: &Arc, ball: &Ball, tol: f64) -> Vec<f64> {
        use core::f64::consts::{PI, TAU};
        let slack = tol / ball.r;
        let clamped = |a: f64| {
            let a = a.rem_euclid(TAU);
            if a <= PI + slack {
                Some(a.min(PI))
            } else {
                (a >= TAU - slack).then_some(0.0)
            }
        };
        let (nz, nx) = (arc.n.dot(self.z), arc.n.dot(self.x));
        let lean = (nz * nz + nx * nx).sqrt();
        if arc.h.abs() + ball.r * lean <= tol {
            let angle = |p: Point3| {
                let d = p - ball.centre;
                clamped(atan2(d.dot(self.x), d.dot(self.z)))
            };
            let ends = arc.ends().into_iter().filter_map(angle);
            let own = [0.0, PI].into_iter();
            let own = own.filter(|&a| arc.holds(ball.centre + self.at(a) * ball.r, tol));
            let mut all: Vec<f64> = ends.chain(own).collect();
            all.sort_by(f64::total_cmp);
            return match (all.first(), all.last()) {
                (Some(&a), Some(&b)) => vec![a, b],
                _ => all,
            };
        }
        let (over, half) = arc.chord(ball, [nz, nx], arc.n.dot(self.z.cross(self.x)));
        if over < -tol {
            return Vec::new();
        }
        let mid = atan2(nx, nz);
        [mid - half, mid + half]
            .into_iter()
            .filter_map(clamped)
            .filter(|&a| arc.holds(ball.centre + self.at(a) * ball.r, tol))
            .collect()
    }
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
    /// The poles a rim runs through, by their angles from the upper.
    poles: Vec<f64>,
    /// The seam's stops, from its upper end to its lower; none where the face has no seam.
    seam: Vec<Halt>,
    /// The place on its rim of every angle the seam stops at and of every pole a rim runs through,
    /// by the rim and the angle ([`hit`]). The one that told that the rim is met there: [`write`]
    /// puts the vertex at it and looks for no other.
    hits: BTreeMap<Hit, Place>,
    /// The corners of the rims that go to the pole they are at.
    standing: Standing,
}

/// A rim and an angle from the upper pole, by its bits.
type Hit = (usize, u64);

fn hit(rim: usize, a: f64) -> Hit {
    // the upper pole is at 0 and never at -0
    (rim, (a + 0.0).to_bits())
}

/// A stop down a seam: the angles from the upper pole at which it arrives and leaves, one but where
/// it meets a rim more than once, and the rim there, `None` at a pole inside the face.
type Halt = (f64, f64, Option<usize>);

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
/// [`LocalError::Stopped`] where the caller stopped it, and a spent budget as itself
/// ([`LocalError::spent`]).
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
    let mut budget = cx.budget();
    let mut meter = Meter::new(&mut budget, cx.stop);
    let laying = read(&draft, &[dome], &own, res, &mut meter);
    let laying = match laying {
        Ok(Ok(laying)) => laying,
        Ok(Err(_)) => return Ok(None),
        Err(halt) => return Err(halt),
    };
    let edit = || -> Result<(), LocalError> {
        let mut corners = BTreeSet::new();
        for &f in flats {
            for u in body.face(f).ok_or_else(|| absent(f.into()))?.uses() {
                corners.extend(u.edge().geometry().ends);
            }
            draft.remove_face(f).ok_or_else(|| absent(f.into()))?;
        }
        let fits = write_one(&mut draft, dome, &own, laying, &mut meter)?;
        // A corner of the flats goes with them. Where anything else ends at it, `finish` refuses.
        for v in corners {
            if draft.vertex(v).is_some() && !on(&draft, dome, v) {
                draft.remove_vertex(v).ok_or_else(|| absent(v.into()))?;
            }
        }
        Ok(pcurves(&mut draft, dome, fits, &mut meter, cx)?)
    };
    let made = edit().and_then(|()| {
        let made = draft.finish(cx.doc);
        made.map_err(|un| LocalDefect::Finish(un.cause).into())
    });
    made.map(Some).map_err(|why| match why {
        _ if cx.stop.is_set() => LocalError::Stopped,
        why if why.spent() => why,
        LocalError::Defect(cause) => LocalError::Defect(LocalDefect::Cap {
            face: dome,
            cause: Box::new(cause),
        }),
        why => why,
    })
}

/// Writes the pcurves of ball `g` as [`write`] says: fitted where `fits`, else in closed form.
fn pcurves(
    draft: &mut Draft,
    g: FaceId,
    fits: bool,
    meter: &mut Meter<'_>,
    cx: &Cx<'_>,
) -> Result<(), LocalDefect> {
    if fits {
        let (budget, stop) = meter.parts();
        draft
            .write_pcurves_fitting(g, cx.doc, cx.settings.proofs, budget, stop)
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
/// [`LocalError::Stopped`] where the caller stopped it, and a spent budget as itself
/// ([`LocalError::spent`]).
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
    let mut budget = cx.budget();
    let mut meter = Meter::new(&mut budget, cx.stop);
    let Ok(laying) = read(draft, &faces, &own, res, &mut meter)? else {
        return Ok(false);
    };
    let edit = || -> Result<(), LocalError> {
        for &f in faces.iter().filter(|&&f| f != g) {
            draft.merge_face(f, g).ok_or_else(|| absent(f.into()))?;
        }
        let fits = write_one(draft, g, &own, laying, &mut meter)?;
        Ok(pcurves(draft, g, fits, &mut meter, cx)?)
    };
    edit().map(|()| true).map_err(|e| match cx.stop.check() {
        Err(_) => LocalError::Stopped,
        Ok(()) => e,
    })
}

/// `body` with the ball of `face` placed about the axis its several rims share, and its seam laid
/// down it from a vertex of the first; `None` where they share none, it is the ball's own, or a pole
/// of the new placing is on a rim. The same point set, facing the same way.
///
/// # Errors
///
/// [`LocalError::Stopped`]; the budget's exhaustion.
pub(super) fn about_rims(
    body: &Brep,
    face: Face<'_>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Brep, Changes)>, LocalError> {
    let mut meter = Meter::new(budget, cx.stop);
    for l in &face.record().loops {
        meter.spend(l.uses.len())?;
    }
    let Some((mut draft, own)) = turned_about_rims(body, face, cx) else {
        return Ok(None);
    };
    let (g, res) = (face.id(), cx.doc.resolution());
    let Ok(laying) = read(&draft, &[g], &own, res, &mut meter)? else {
        return Ok(None);
    };
    let fits = match write_one(&mut draft, g, &own, laying, &mut meter) {
        Ok(fits) => fits,
        Err(e) if e.spent() => return Err(e),
        Err(_) => return Ok(None),
    };
    match pcurves(&mut draft, g, fits, &mut meter, cx).map_err(LocalError::from) {
        Ok(()) => Ok(draft.finish(cx.doc).ok()),
        Err(_) if cx.stop.is_set() => Err(LocalError::Stopped),
        Err(e) if e.spent() => Err(e),
        Err(_) => Ok(None),
    }
}

/// `body` as a draft with the ball of `face` placed as [`about_rims`] says, its seam not yet laid,
/// and the edges that go.
fn turned_about_rims(
    body: &Brep,
    face: Face<'_>,
    cx: &Cx<'_>,
) -> Option<(Draft, BTreeSet<EdgeId>)> {
    let res = cx.doc.resolution();
    let (Surface::Sphere(sphere), g) = (face.surface(), face.id()) else {
        return None;
    };
    let ball = Ball::of(sphere)?;
    let own = own_with(body, g, &BTreeSet::new())?;
    let geom = |e: EdgeId| body.edge(e).map(Edge::geometry);
    let real: Vec<EdgeUse> = (face.record().loops.iter().flat_map(|l| &l.uses))
        .filter(|u| !own.contains(&u.edge))
        .cloned()
        .collect();
    let rims = chains(&real, |e| geom(e).map(|g| g.ends))?;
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
    Some((draft, own))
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
///
/// # Errors
///
/// [`LocalError::Stopped`]; the budget's exhaustion. Every use is paid for before it is read, once
/// for each search of its rim.
pub(crate) fn read(
    draft: &Draft,
    on: &[FaceId],
    own: &BTreeSet<EdgeId>,
    res: Resolution,
    meter: &mut Meter<'_>,
) -> Result<Result<Laying, Unlaid>, LocalError> {
    let mut ball = None;
    let mut real: Vec<EdgeUse> = Vec::new();
    for &g in on {
        let Some(face) = draft.face(g) else {
            return Ok(Err(Unlaid::Rims));
        };
        let Surface::Sphere(sphere) = face.surface() else {
            return Ok(Err(Unlaid::Rims));
        };
        ball = ball.or_else(|| Ball::of(sphere));
        for l in &face.record().loops {
            meter.spend(l.uses.len())?;
            real.extend(l.uses.iter().filter(|u| !own.contains(&u.edge)).cloned());
        }
    }
    let chains = chains(&real, |e| draft.edge(e).map(|e| e.geometry().ends));
    let (Some(ball), Some(chains)) = (ball, chains) else {
        return Ok(Err(Unlaid::Rims));
    };
    let mut rims = Vec::new();
    for uses in chains {
        match rim(draft, uses, &ball, res, meter)? {
            Ok(rim) => rims.push(rim),
            Err(why) => return Ok(Err(why)),
        }
    }
    // The ends of the seam: each pole, or the one rim that runs through it or keeps the face off it.
    let end = |k: usize, angle: f64| -> Option<End> {
        let mut off = (rims.iter().enumerate()).filter(|(_, r)| r.holds.get(k) == Some(&false));
        match (off.next(), off.next()) {
            (None, _) => Some(End::Pole(angle)),
            (Some((i, _)), None) => Some(End::Rim(i)),
            // two rims that touch at the pole, or whose far sides overlap
            _ => None,
        }
    };
    let (Some(upper), Some(lower)) = (end(0, 0.0), end(1, core::f64::consts::PI)) else {
        return Ok(Err(Unlaid::Rims));
    };
    let seam = match [upper, lower] {
        // Both poles are off the face past the one rim, or on it: no loop runs round the axis, and
        // the face has no seam. That rim is its outer loop.
        [End::Rim(i), End::Rim(j)] if i == j => {
            let outer = rims.remove(i);
            rims.insert(0, outer);
            Vec::new()
        }
        ends => match stops(&rims, ends, ALLOWANCE * res.zone().mm() / ball.r, meter)? {
            Some(seam) => seam,
            None => return Ok(Err(Unlaid::Rims)),
        },
    };
    let mut poles = Vec::new();
    let mut hits = BTreeMap::new();
    for (i, r) in rims.iter().enumerate() {
        for (at, a) in r.at_pole.into_iter().zip([0.0, core::f64::consts::PI]) {
            if let Some(place) = at {
                poles.push(a);
                hits.insert(hit(i, a), place);
            }
        }
    }
    // each other stop on a rim is a place of it
    for &(a, b, i) in &seam {
        let Some((i, rim)) = i.and_then(|i| Some((i, rims.get(i)?))) else {
            continue;
        };
        for a in [a, b] {
            if hits.contains_key(&hit(i, a)) {
                continue;
            }
            let near = ALLOWANCE * res.zone().mm();
            let place = place_at(draft, &rim.uses, ball.seam(a), near, meter)?;
            let Some(place) = place else {
                return Ok(Err(Unlaid::Rims));
            };
            hits.insert(hit(i, a), place);
        }
    }
    let standing = match standing(draft, &rims, &hits, &ball, res, meter)? {
        Ok(standing) => standing,
        Err(why) => return Ok(Err(why)),
    };
    if let Some(why) = short(draft, &ball, &seam, &hits, &standing, res, meter)? {
        return Ok(Err(why));
    }
    Ok(Ok(Laying {
        ball,
        rims,
        poles,
        seam,
        hits,
        standing,
    }))
}

/// The rim `uses` of `ball` as [`read`] needs it: where the poles are to it, and where the seam's
/// meridian meets it.
fn rim(
    draft: &Draft,
    uses: Vec<EdgeUse>,
    ball: &Ball,
    res: Resolution,
    meter: &mut Meter<'_>,
) -> Result<Result<Rim, Unlaid>, LocalError> {
    let zone = res.zone().mm();
    meter.spend(uses.len())?;
    let geom = |e: EdgeId| draft.edge(e).map(Edge::geometry);
    let arcs: Option<Vec<Arc>> = uses
        .iter()
        .map(|u| Arc::of(geom(u.edge)?, u.sense, ball))
        .collect();
    let (Some(arcs), Some(first)) = (arcs, uses.first()) else {
        return Ok(Err(Unlaid::Rims));
    };
    let untold = Unlaid::PoleOnRim(first.edge);
    let arcs = in_one(arcs, ball);
    let whole = rim_of(&uses, geom, zone).is_some();
    let (mut holds, mut on, mut at_pole) = ([false; 2], [false; 2], [None; 2]);
    let poles = [ball.z, -ball.z].into_iter();
    let read = holds.iter_mut().zip(&mut on).zip(&mut at_pole);
    for (z, ((holds, on), at)) in poles.zip(read) {
        let beside = if whole {
            beside(draft, &uses, ball, z, res, meter)?
        } else {
            side_of(draft, &uses, &arcs, ball, z, res, meter)?
        };
        match beside {
            None => return Ok(Err(untold)),
            Some(Beside::On(place)) => (*on, *at) = (true, Some(place)),
            Some(Beside::Off { held }) => *holds = held,
        }
    }
    // Where the seam's meridian meets it, places nearer than a vertex is wide being one.
    let down = Half {
        z: ball.z,
        x: ball.x,
    };
    meter.spend(arcs.len())?;
    let mut met: Vec<(f64, usize)> = Vec::new();
    for (i, arc) in arcs.iter().enumerate() {
        let at = down.meets(arc, ball, ALLOWANCE * zone);
        met.extend(at.into_iter().map(|a| (a, i)));
    }
    // A pole on a rim of arcs is where the seam starts or ends, so it meets the rim there: a place no
    // farther from it than a rim it is on may be is that one, read off a corner beside it. It has to
    // be on an arc that comes to the pole's own place on the rim.
    for (at, pole) in at_pole.iter().zip([0.0, core::f64::consts::PI]) {
        let Some(place) = at.filter(|_| !whole) else {
            continue;
        };
        let reach = on_pole(ball, res);
        let near = |a: f64| (a - pole).abs() * ball.r <= 2.0 * reach;
        for (_, i) in met.iter().filter(|(a, _)| near(*a)) {
            let own = arcs.get(*i).map(|arc| arc.distance(place.point()));
            if own.is_none_or(|d| d > ALLOWANCE * zone) {
                return Ok(Err(untold));
            }
        }
        met.retain(|(a, _)| !near(*a));
        met.push((pole, usize::MAX));
    }
    let mut meets: Vec<f64> = met.into_iter().map(|(a, _)| a).collect();
    meets.sort_by(f64::total_cmp);
    meets.dedup_by(|b, a| (*b - *a) * ball.r <= ALLOWANCE * zone);
    Ok(Ok(Rim {
        uses,
        holds,
        whole,
        meets,
        at_pole,
    }))
}

/// The arcs of a closed rim with those that go on round one circle as one: a rim is read by its
/// circles, however many vertices divide it.
fn in_one(arcs: Vec<Arc>, ball: &Ball) -> Vec<Arc> {
    let size = (Point3::ORIGIN - ball.centre).length() + ball.r;
    let same = |a: &Arc, b: &Arc| {
        let near = rounding_of_copies(size).mm();
        (a.n - b.n).length() * ball.r <= near
            && (a.h - b.h).abs() <= near
            && (a.end() - b.start()).length() <= near
    };
    let mut out: Vec<Arc> = Vec::with_capacity(arcs.len());
    for arc in arcs {
        match out.last_mut() {
            Some(last) if same(last, &arc) => last.run_on(&arc),
            _ => out.push(arc),
        }
    }
    if out.len() > 1
        && let Some(last) = out.pop()
    {
        match out.first_mut() {
            Some(first) if same(&last, first) => {
                let mut on = last;
                on.run_on(first);
                *first = on;
            }
            _ => out.push(last),
        }
    }
    out
}

/// Where the pole of `ball` in the direction `z` is to the rim `uses` of several circles, whose
/// arcs are `arcs`; `None` where that is not told.
///
/// On the rim as in [`beside`]. Off it, great circles from the pole to places on the arcs are
/// followed to the first place where each meets the rim: up to there it stays on one side, the
/// arc's own there. The one is read that crosses the most clearly, by how far it is from the arc's
/// ends and how steeply it goes over; it has to be told by more than a pole may stand off a rim it
/// is on.
fn side_of(
    draft: &Draft,
    uses: &[EdgeUse],
    arcs: &[Arc],
    ball: &Ball,
    z: Vec3,
    res: Resolution,
    meter: &mut Meter<'_>,
) -> Result<Option<Beside>, LocalError> {
    let on = on_pole(ball, res);
    let pole = ball.centre + z * ball.r;
    meter.spend(arcs.len())?;
    let at = at_pole(ball, res);
    if through(arcs, pole, at)
        && let Some(place) = place_at(draft, uses, pole, at, meter)?
    {
        return Ok(Some(Beside::On(place)));
    }
    let held = side_by_arcs(arcs, ball, z, [on, told(ball, res)], meter)?;
    Ok(held.map(|held| Beside::Off { held }))
}

/// Whether the rim `arcs` runs through the pole at `p`: it comes within `on` of it, and it can be cut
/// there. Where a corner of it is farther than that from the pole, but no farther from the rim's place
/// nearest the pole, the piece between the two would be no longer than a vertex is wide. The pole is
/// then beside the rim, on the side its arcs tell.
fn through(arcs: &[Arc], p: Point3, on: f64) -> bool {
    let mut beside = false;
    for arc in arcs {
        // what is not told counts as near the pole, and as no corner beside it
        let near = |a: Point3, b: Point3| (a - b).length() <= on + arc.loose;
        let corner = |a: Point3, b: Point3| (a - b).length() <= on - arc.loose;
        let foot = arc.foot(p);
        if !near(foot, p) {
            continue;
        }
        if arc.whole() {
            return true;
        }
        // a corner at the pole decides, whichever arc comes first
        if arc.ends().iter().any(|e| near(*e, p)) {
            return true;
        }
        beside |= !arc.ends().iter().any(|e| corner(*e, foot));
    }
    beside
}

/// Whether the pole of `ball` in the direction `z`, through which no arc of the closed rim `arcs` runs
/// ([`through`]), is on the face's side of it; `None` where that is not told.
///
/// Read from the great circles that cross the rim clearly ([`side_crossed`]). A pole just outside a
/// corner of the rim has none: each that crosses the rim does so beside the corner or along an arc.
/// There the one that leaves straight away from the rim's nearest place tells it, by the way it first
/// goes over the rim, or by the opposite pole where it comes to that without. `least` is how clear of
/// the corners it has to run ([`crossings`]). Beside two arcs at once that one runs along the other arc,
/// no clearer of it than the pole is: where it tells nothing, the one straight away from the rim's
/// nearest corner does, which leaves both.
fn side_by_arcs(
    arcs: &[Arc],
    ball: &Ball,
    z: Vec3,
    [on, least]: [f64; 2],
    meter: &mut Meter<'_>,
) -> Result<Option<bool>, LocalError> {
    if let Some(held) = side_crossed(arcs, ball, z, on, meter)? {
        return Ok(Some(held));
    }
    let pole = ball.centre + z * ball.r;
    let nearest = |to: &mut dyn Iterator<Item = Point3>| {
        to.map(|p| p - pole)
            .min_by(|a, b| a.length().total_cmp(&b.length()))
    };
    for corner in [false, true] {
        meter.spend(arcs.len())?;
        let to = if corner {
            let cut = arcs.iter().filter(|arc| !arc.whole());
            nearest(&mut cut.flat_map(Arc::ends))
        } else {
            nearest(&mut arcs.iter().map(|arc| arc.foot(pole)))
        };
        let Some(to) = to else { continue };
        let flat = to - z * to.dot(z);
        if flat.length() == 0.0 {
            continue;
        }
        let away = Ball {
            x: flat * (-1.0 / flat.length()),
            z,
            ..*ball
        };
        let held = match crossings(arcs, &away, least, meter)?.as_deref() {
            None => None,
            Some([(_, into), ..]) => Some(!into),
            Some([]) => side_crossed(arcs, ball, -z, on, meter)?,
        };
        if held.is_some() {
            return Ok(held);
        }
    }
    Ok(None)
}

/// The side of the pole in the direction `z` of `ball` as great circles from it to places on the arcs
/// tell it where they cross the rim ([`side_of`]); `None` where none does by 4 times `on`.
fn side_crossed(
    arcs: &[Arc],
    ball: &Ball,
    z: Vec3,
    on: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<bool>, LocalError> {
    let mut best: Option<(f64, bool)> = None;
    // The places on each arc that are aimed at. An arc that comes near the pole at an end and goes
    // on almost along a great circle through it is crossed well near that end only.
    let steps = [1.0, 4.0, 16.0, 32.0, 48.0, 60.0, 63.0].map(|i| i / 64.0);
    for to in arcs.iter().flat_map(|arc| {
        let from = arc.interval.min();
        steps.map(|s| arc.circle.point(from + s * arc.interval.length()))
    }) {
        // every arc is looked at from each
        meter.spend(arcs.len())?;
        let d = to - ball.centre;
        let flat = d - z * d.dot(z);
        let len = flat.length();
        if len <= on {
            continue;
        }
        let half = Half {
            z,
            x: flat * (1.0 / len),
        };
        let first = arcs
            .iter()
            .flat_map(|arc| {
                let at = half.meets(arc, ball, on).into_iter();
                at.map(move |a| (a, arc))
            })
            .min_by(|(a, _), (b, _)| a.total_cmp(b));
        let Some((a, arc)) = first else { continue };
        let p = ball.centre + half.at(a) * ball.r;
        let clear = if arc.whole() {
            f64::INFINITY
        } else {
            (arc.ends().iter()).fold(f64::INFINITY, |m, e| m.min((*e - p).length()))
        };
        // how fast the height over the arc's plane changes on the way out
        let rise = arc.n.dot(half.x * cos(a) - z * sin(a));
        let clear = (clear * rise.abs()).min(ball.r * rise.abs()) - 4.0 * arc.loose;
        if best.is_none_or(|(c, _)| clear > c) {
            best = Some((clear, rise < 0.0));
        }
    }
    Ok(best
        .filter(|(clear, _)| *clear > 4.0 * on)
        .map(|(_, held)| held))
}

/// Where a pole of a ball is to a rim of its face.
enum Beside {
    /// On it, at this place, where [`write`] puts a vertex.
    On(Place),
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

/// How far from a pole of `ball` a place is at it, compared in space: the zone and the rounding of their
/// places.
fn at_pole(ball: &Ball, res: Resolution) -> f64 {
    let size = (Point3::ORIGIN - ball.centre).length() + ball.r;
    (res.zone() + rounding_of_copies(size)).mm()
}

/// How far from the seam's meridian a corner is beside it, and how far past a rim's circle the meridian
/// crosses it: the zone, exactly a zone too. The two are compared in space, so the limit gives way by the
/// rounding of their places and by no more, wherever the ball is ([`on_pole`] allows for a latitude, which
/// loses far more away from the origin).
fn told(ball: &Ball, res: Resolution) -> f64 {
    let size = (Point3::ORIGIN - ball.centre).length() + ball.r;
    res.zone().mm() - rounding_of_copies(size).mm()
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
    meter: &mut Meter<'_>,
) -> Result<Option<Beside>, LocalError> {
    let on = on_pole(ball, res);
    let pole = ball.centre + z * ball.r;
    if let Some(place) = place_at(draft, uses, pole, on, meter)? {
        return Ok(Some(Beside::On(place)));
    }
    meter.spend(uses.len())?;
    let held = side_of_circle(draft, uses, ball, z, on);
    Ok(held.map(|held| Beside::Off { held }))
}

/// Whether the pole in the direction `z` is on the face's side of a rim of one circle ([`beside`]).
fn side_of_circle(draft: &Draft, uses: &[EdgeUse], ball: &Ball, z: Vec3, on: f64) -> Option<bool> {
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
    side
}

/// The stops down the seam from `ends[0]`, the upper, to `ends[1]`: from where its meridian last
/// meets one rim, on in the face to where it first meets the next. `None` where two rims are met
/// within `apart` of each other.
fn stops(
    rims: &[Rim],
    ends: [End; 2],
    apart: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<Vec<Halt>>, LocalError> {
    let [first, last] = ends;
    let last_of = |i: usize| rims.get(i).and_then(|r| r.meets.last()).copied();
    let (mut at, mut left) = match first {
        End::Pole(a) => (a, None),
        End::Rim(i) => match last_of(i) {
            Some(a) => (a, Some(i)),
            None => return Ok(None),
        },
    };
    // Every meeting down the meridian, gone over once: the seam only runs on, so one it has left behind
    // is behind each later stop too.
    let count: usize = rims.iter().map(|r| r.meets.len() + 1).sum();
    meter.spend(count)?;
    let mut all: Vec<(f64, usize)> = (rims.iter().enumerate())
        .flat_map(|(i, r)| r.meets.iter().map(move |&a| (a, i)))
        .collect();
    all.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut all = all.into_iter();
    let mut stops: Vec<Halt> = vec![(at, at, left)];
    loop {
        let next = all.find(|&(a, i)| left != Some(i) && a > at - apart);
        let Some((a, i)) = next else {
            let End::Pole(a) = last else {
                return Ok(None);
            };
            stops.push((a, a, None));
            return Ok((a > at + apart).then_some(stops));
        };
        if a <= at + apart {
            return Ok(None);
        }
        if matches!(last, End::Rim(j) if j == i) {
            stops.push((a, a, Some(i)));
            return Ok(Some(stops));
        }
        let Some(b) = last_of(i) else {
            return Ok(None);
        };
        at = b;
        left = Some(i);
        stops.push((a, at, left));
    }
}

/// What [`write`] leaves to its caller.
pub(crate) struct Written {
    /// Whether a rim runs through a pole, so that the pcurves are to be fitted.
    pub(crate) fits: bool,
    /// The vertices the old seam and pole edges ended at, for [`drop_loose`].
    pub(crate) loose: BTreeSet<VertexId>,
}

/// Lays the seam that [`read`] gave on ball `g` in `draft`, the edges `own` taken out. The pcurves
/// are left to the caller, fitted where a rim runs through a pole: its arcs there have no closed
/// form (but one that is a meridian).
///
/// The face keeps its id. The vertices `own` ended at stay, for [`drop_loose`] once every ball is
/// written, which takes those out that nothing ends at; a pole laid in
/// the face is a new vertex with no history from the old one, at the old place too. A new end inside an
/// arc splits its edge, and has that split for its history. A vertex of a rim stays with its id, a
/// corner that an old pole or seam ended at as well, and may be where the new seam or a pole ends. So
/// there is no general pairing of the old poles with the new.
///
/// # Errors
///
/// [`LocalError::Defect`] where a place [`read`] gave cannot be written; [`LocalError::Stopped`]; the
/// budget's exhaustion.
pub(crate) fn write(
    draft: &mut Draft,
    g: FaceId,
    own: &BTreeSet<EdgeId>,
    laying: Laying,
    meter: &mut Meter<'_>,
) -> Result<Written, LocalError> {
    let Laying {
        ball,
        rims,
        poles,
        seam,
        hits,
        standing,
    } = laying;
    stand_at(draft, &standing, meter)?;
    // the face's loops are its rims from here on, each in its place in `rims`
    meter.spend(rims.iter().map(|r| r.uses.len()).sum())?;
    let loops = rims.into_iter().map(|r| LoopRecord::new(r.uses)).collect();
    draft
        .edit_face(g, |rec| rec.loops = loops)
        .ok_or_else(|| absent(g.into()))?;
    let mut loose = BTreeSet::new();
    for &e in own {
        meter.spend(1)?;
        let (geom, _) = draft.remove_edge(e).ok_or_else(|| absent(e.into()))?;
        loose.extend(geom.ends);
    }
    let at = vertices(draft, &hits, meter)?;
    // the poles on a rim that the seam does not end at
    let ended = |p: f64| seam.iter().any(|&(a, b, _)| a == p || b == p);
    meter.spend(seam.len() * poles.len() + at.len())?;
    let left: BTreeSet<u64> = (poles.iter().filter(|&&p| !ended(p)))
        .map(|&p| hit(0, p).1)
        .collect();
    for (&(rim, bits), &v) in &at {
        if left.contains(&bits) {
            pole_on_rim(draft, g, rim, v, meter)?;
        }
    }
    if !seam.is_empty() {
        lay_between(draft, g, &ball, &seam, &poles, &at, meter)?;
    }
    Ok(Written {
        fits: !poles.is_empty(),
        loose,
    })
}

/// [`write`] for one ball, the vertices its old seam leaves taken out; whether its pcurves are fitted.
fn write_one(
    draft: &mut Draft,
    g: FaceId,
    own: &BTreeSet<EdgeId>,
    laying: Laying,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let Written { fits, loose } = write(draft, g, own, laying, meter)?;
    drop_loose(draft, loose, meter)?;
    Ok(fits)
}

/// Takes those of the vertices `loose` out of `draft` that no edge ends at: one walk over the edges,
/// however many balls left them, and none past the last that is found in use ([`each_edge`]).
///
/// # Errors
///
/// [`LocalError::Stopped`]; the budget's exhaustion.
pub(crate) fn drop_loose(
    draft: &mut Draft,
    mut loose: BTreeSet<VertexId>,
    meter: &mut Meter<'_>,
) -> Result<(), LocalError> {
    if loose.is_empty() {
        return Ok(());
    }
    each_edge(draft, meter, |e| {
        for v in e.geometry().ends {
            loose.remove(&v);
        }
        !loose.is_empty()
    })?;
    for v in loose {
        meter.spend(1)?;
        draft.remove_vertex(v).ok_or_else(|| absent(v.into()))?;
    }
    Ok(())
}

/// The vertex at each of `hits`: the corner that is there, or the arc cut at it.
fn vertices(
    draft: &mut Draft,
    hits: &BTreeMap<Hit, Place>,
    meter: &mut Meter<'_>,
) -> Result<BTreeMap<Hit, VertexId>, LocalError> {
    meter.spend(hits.len())?;
    let mut out = BTreeMap::new();
    let mut cuts: BTreeMap<EdgeId, Vec<(f64, Hit)>> = BTreeMap::new();
    for (&at, place) in hits {
        match *place {
            Place::Vertex(v, _) => {
                out.insert(at, v);
            }
            Place::Inside(e, t, _) => cuts.entry(e).or_default().push((t, at)),
        }
    }
    for (edge, mut at) in cuts {
        at.sort_by(|a, b| a.0.total_cmp(&b.0));
        let ts: Vec<f64> = at.iter().map(|(t, _)| *t).collect();
        // perf: a cut goes over the loops of its edge's faces
        for fin in draft.edge(edge).into_iter().flat_map(Edge::fins) {
            for lp in draft.face(fin.face).iter().flat_map(|f| &f.record().loops) {
                meter.spend((1 + lp.uses.len()) * ts.len())?;
            }
        }
        let made = match draft.split_edge_at(edge, &ts) {
            Ok(made) => made,
            Err(SplitError::Full(t)) => return Err(LocalDefect::Full(t).into()),
            Err(SplitError::Absent(a)) => return Err(LocalDefect::Absent(a).into()),
            Err(_) => return Err(LocalDefect::Boundary.into()),
        };
        out.extend(at.iter().zip(made).map(|((_, at), (v, _))| (*at, v)));
    }
    Ok(out)
}

/// The corners that go to the pole beside them ([`standing`]), and what that does to the edges there.
#[derive(Default)]
struct Standing {
    /// Each such corner, with the way from it to the pole.
    by: BTreeMap<VertexId, Vec3>,
    /// The new interval of each edge that ends at one.
    runs: BTreeMap<EdgeId, Extent1d>,
}

impl Standing {
    /// The record of the corner `v` once it stands where it goes: the distance, or its own where that is
    /// more.
    fn record(&self, draft: &Draft, v: VertexId) -> Option<Recorded> {
        let old = draft.vertex(v).and_then(|v| v.accuracy().copied());
        let Some(mut r) =
            (self.by.get(&v)).and_then(|off| Recorded::measured(Length::from_mm(off.length())))
        else {
            return old;
        };
        if let Some(old) = old {
            r.acc = if old.acc > r.acc { old.acc } else { r.acc };
            r.basis = r.basis.join(old.basis);
        }
        Some(r)
    }
}

/// The corners of the rims of arcs `rims` that `hits` has at a pole of `ball`, each to go to the pole
/// itself where it is no farther from it than a fitted entity may be from what it stands for
/// ([`Resolution::approx`]): the edges that end there run on or stop short to be nearest it. Else an arc
/// would go on past the pole by less than a vertex is wide. [`Unlaid::Short`] for an edge that has
/// nothing left then.
fn standing(
    draft: &Draft,
    rims: &[Rim],
    hits: &BTreeMap<Hit, Place>,
    ball: &Ball,
    res: Resolution,
    meter: &mut Meter<'_>,
) -> Result<Result<Standing, Unlaid>, LocalError> {
    let mut to = Standing::default();
    for (i, _) in rims.iter().enumerate().filter(|(_, r)| !r.whole) {
        for a in [0.0, core::f64::consts::PI] {
            if let Some(Place::Vertex(v, p)) = hits.get(&hit(i, a)) {
                let off = ball.seam(a) - *p;
                if off.length() > 0.0 && off.length() <= res.approx().mm() {
                    to.by.insert(*v, off);
                }
            }
        }
    }
    if to.by.is_empty() {
        return Ok(Ok(to));
    }
    let mut none_left = None;
    each_edge(draft, meter, |e| {
        let geom = e.geometry();
        let EdgeShape::Curve { curve, interval } = &geom.shape else {
            return true;
        };
        let [start, end] = geom.ends.map(|v| to.by.get(&v));
        if start.is_none() && end.is_none() {
            return true;
        }
        // to first order: what is left is the way squared over the curve's radius
        let on = |t: f64, by: Option<&Vec3>| {
            let d = curve.jet::<1>(t, Approach::Above).d[0];
            by.map_or(t, |by| t + by.dot(d) / d.dot(d))
        };
        match Extent1d::new(on(interval.min(), start), on(interval.max(), end)) {
            Some(run) => {
                to.runs.insert(e.id(), run);
            }
            None => none_left = none_left.or_else(|| Some(e.id())),
        }
        true
    })?;
    Ok(none_left.map_or(Ok(to), |e| Err(Unlaid::Short(e))))
}

/// Why the seam down `stops` cannot be laid with its ends at `hits`, where an edge it makes would be none:
/// a piece of a rim's arc between two cuts, or between a cut and the arc's end, an arc that ends at a
/// corner of `to`, or a stretch of the seam itself. Told by the rule by which the finish refuses an edge
/// as too short ([`Draft::edge_short`]), from each piece's own interval and the records its ends will have.
fn short(
    draft: &Draft,
    ball: &Ball,
    stops: &[Halt],
    hits: &BTreeMap<Hit, Place>,
    to: &Standing,
    res: Resolution,
    meter: &mut Meter<'_>,
) -> Result<Option<Unlaid>, LocalError> {
    let mut far = None;
    meter.spend(hits.len() + to.runs.len())?;
    let mut cuts: BTreeMap<EdgeId, Vec<f64>> = to.runs.keys().map(|&e| (e, Vec::new())).collect();
    for place in hits.values() {
        if let Place::Inside(e, t, _) = *place {
            cuts.entry(e).or_default().push(t);
        }
    }
    for (e, mut at) in cuts {
        meter.spend(at.len() + 1)?;
        let edge = draft.edge(e).ok_or_else(|| absent(e.into()))?;
        let geom = edge.geometry();
        let EdgeShape::Curve { curve, interval } = &geom.shape else {
            continue;
        };
        let run = to.runs.get(&e).unwrap_or(interval);
        at.sort_by(f64::total_cmp);
        at.insert(0, run.min());
        at.push(run.max());
        // a cut's vertex has the edge's record
        let own = geom.accuracy.as_deref();
        let [first, last] = geom.ends.map(|v| to.record(draft, v));
        let pieces = at.len() - 1;
        for (i, w) in at.windows(2).enumerate() {
            let &[a, b] = w else { continue };
            let ends = [
                if i == 0 { first.as_ref() } else { own },
                if i + 1 == pieces { last.as_ref() } else { own },
            ];
            let piece = Extent1d::new(a, b).filter(|_| a < b);
            let none = match piece {
                Some(piece) => no_edge(draft, (curve, piece), own, ends, &mut far, res, meter)?,
                None => true,
            };
            if none {
                return Ok(Some(Unlaid::Short(e)));
            }
        }
    }
    meter.spend(stops.len())?;
    let record = |a: f64, rim: Option<usize>| match hits.get(&hit(rim?, a))? {
        Place::Vertex(v, _) => to.record(draft, *v),
        Place::Inside(e, ..) => draft.edge(*e)?.geometry().accuracy.as_deref().copied(),
    };
    for w in stops.windows(2) {
        let &[(_, a, above), (b, _, below)] = w else {
            continue;
        };
        let Some(EdgeShape::Curve { curve, interval }) = ball.meridian(a, b) else {
            return Ok(Some(Unlaid::Rims));
        };
        let (upper, lower) = (record(a, above), record(b, below));
        let ends = [lower.as_ref(), upper.as_ref()];
        if no_edge(draft, (&curve, interval), None, ends, &mut far, res, meter)? {
            return Ok(Some(Unlaid::Rims));
        }
    }
    Ok(None)
}

/// Whether the finish would refuse an edge along `curve` over `over` in `draft` as too short, with the
/// record `own` and those of its two `ends`. `far` is the draft's farthest vertex, read once it is asked for.
fn no_edge(
    draft: &Draft,
    (curve, over): (&Curve, Extent1d),
    own: Option<&Recorded>,
    ends: [Option<&Recorded>; 2],
    far: &mut Option<[f64; 3]>,
    res: Resolution,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let zone = res.zone().mm();
    let reach = own.map_or(zone, |r| r.acc.length().mm().max(zone));
    let chord = curve.point(over.max()) - curve.point(over.min());
    let known = ends_rounding(ends, res);
    let under = |at: [f64; 3]| {
        let least = shortest_edge(res, reach, chord, at, known);
        edge_within(curve, over, Length::from_mm(least.next_down()))
    };
    // No rounding makes the limit more than it is at the origin.
    // perf: so the vertices are read only for an edge about the resolution long.
    if !under([0.0; 3]) {
        return Ok(false);
    }
    let at = match *far {
        Some(at) => at,
        None => *far.insert(draft.farthest_vertex(|n| meter.spend(n))?),
    };
    Ok(under(at))
}

/// Puts each corner of `to` on the pole beside it, which its rim was read to run through there, and the
/// ends of its edges with it. The distance is the vertex's record.
fn stand_at(draft: &mut Draft, to: &Standing, meter: &mut Meter<'_>) -> Result<(), LocalError> {
    meter.spend(to.runs.len() + to.by.len())?;
    for (&e, &run) in &to.runs {
        let geom = draft.edge_mut(e).ok_or_else(|| absent(e.into()))?;
        if let EdgeShape::Curve { interval, .. } = &mut geom.shape {
            *interval = run;
        }
    }
    for (&v, &off) in &to.by {
        let record = to.record(draft, v);
        let rec = draft.vertex_mut(v).ok_or_else(|| absent(v.into()))?;
        rec.point += off;
        rec.accuracy = record.map(std::sync::Arc::new);
    }
    Ok(())
}

/// The slots of a draft's edges read on one payment.
const BLOCK: usize = 1024;

/// Shows `look` every edge of `draft`. What is walked is the table's slots, a deleted edge's too, so
/// those are paid for, [`BLOCK`] at a time and before they are read: a stop is heard in a long gap as well.
/// Ends where `look` says that no more are wanted.
fn each_edge(
    draft: &Draft,
    meter: &mut Meter<'_>,
    mut look: impl FnMut(Edge<'_, Drafting<'_>>) -> bool,
) -> Result<(), LocalError> {
    let slots = draft.edge_slots();
    for from in (0..slots).step_by(BLOCK) {
        let to = slots.min(from + BLOCK);
        meter.spend(to - from)?;
        let ids = (from..to).filter_map(|i| u32::try_from(i).ok());
        if !(ids.filter_map(|i| draft.edge(EdgeId::from_raw(i)))).all(&mut look) {
            break;
        }
    }
    Ok(())
}

/// Puts a pole edge at `v`, where a pole of ball `g` is on its rim `l`, between the rim's arcs there.
fn pole_on_rim(
    draft: &mut Draft,
    g: FaceId,
    l: usize,
    v: VertexId,
    meter: &mut Meter<'_>,
) -> Result<(), LocalError> {
    let face = draft.face(g).ok_or_else(|| absent(g.into()))?;
    let lp = face.record().loops.get(l).ok_or(LocalDefect::Boundary)?;
    meter.spend(lp.uses.len())?;
    let i = from(draft, &lp.uses, v).ok_or(LocalDefect::Boundary)?;
    let shape = EdgeGeom::new(EdgeShape::Collapsed, [v, v]);
    let pole = draft.add_edge(shape).map_err(LocalDefect::Full)?;
    let here = UseGeom::Point(Point2::new(0.0, 0.0));
    let put = draft.edit_face(g, |rec| {
        let lp = rec.loops.get_mut(l)?;
        lp.uses.insert(i, EdgeUse::new(pole, Sense::Forward, here));
        Some(())
    });
    Ok(put.flatten().ok_or_else(|| absent(g.into()))?)
}

/// The place among `uses` of the one that starts at `v`.
fn from(draft: &Draft, uses: &[EdgeUse], v: VertexId) -> Option<usize> {
    uses.iter()
        .position(|u| start(draft, u).is_ok_and(|s| s == v))
}

/// The vertex the use `u` starts at.
fn start(draft: &Draft, u: &EdgeUse) -> Result<VertexId, LocalDefect> {
    let edge = draft.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
    let [a, b] = edge.geometry().ends;
    Ok(if u.sense == Sense::Forward { a } else { b })
}

/// The seam laid down `stops`, and the loops it joins written as one. A stop at one of `poles`, a
/// pole its rim runs through, gets a pole edge on either side of the seam. Each stop
/// reads its own rim alone, which is loop `i` of the face for rim `i` ([`write`]).
fn lay_between(
    draft: &mut Draft,
    g: FaceId,
    ball: &Ball,
    stops: &[Halt],
    poles: &[f64],
    hits: &BTreeMap<Hit, VertexId>,
    meter: &mut Meter<'_>,
) -> Result<(), LocalError> {
    meter.spend(stops.len())?;
    // The vertices the seam arrives and leaves at, one vertex but at a hole.
    let mut at: Vec<[VertexId; 2]> = Vec::new();
    for &(a, b, rim) in stops {
        at.push(if let Some(i) = rim {
            let of = |a| hits.get(&hit(i, a)).copied().ok_or(LocalDefect::Boundary);
            [of(a)?, of(b)?]
        } else {
            let pole = VertexRecord::new(ball.seam(a));
            let v = draft.add_vertex(pole).map_err(LocalDefect::Full)?;
            [v, v]
        });
    }
    // The rims' uses now, in pieces at the seam: each taken where the seam comes to it, the others left.
    let mut loops: Vec<Option<Vec<EdgeUse>>> = Vec::new();
    let face = draft.face(g).ok_or_else(|| absent(g.into()))?;
    for l in &face.record().loops {
        meter.spend(l.uses.len())?;
        loops.push(Some(l.uses.clone()));
    }
    let at_rest = UseGeom::Point(Point2::new(0.0, 0.0));
    let mut seams = Vec::new();
    for (s, v) in stops.windows(2).zip(at.windows(2)) {
        let ([above, below], [up, down]) = (s, v) else {
            return Err(LocalDefect::Boundary.into());
        };
        let shape = ball
            .meridian(above.1, below.0)
            .ok_or(LocalDefect::Boundary)?;
        let geom = EdgeGeom::new(shape, [down[0], up[1]]);
        seams.push(draft.add_edge(geom).map_err(LocalDefect::Full)?);
    }
    // Down the seam, round what is met on the way by its one side, round the lower end, and back up
    // by the other side, round the upper end.
    let mut down = Vec::new();
    let mut back = Vec::new();
    for (i, (&(a, _, rim), &[v, w])) in stops.iter().zip(&at).enumerate() {
        let mut turn = if let Some(l) = rim {
            let own = loops.get_mut(l).and_then(Option::take);
            let mut uses = own.ok_or(LocalDefect::Boundary)?;
            // (gone over for where the seam arrives and where it leaves)
            meter.spend(uses.len())?;
            let first = from(draft, &uses, v).ok_or(LocalDefect::Boundary)?;
            uses.rotate_left(first);
            if v == w && poles.contains(&a) {
                for last in [false, true] {
                    let shape = EdgeGeom::new(EdgeShape::Collapsed, [v, v]);
                    let pole = draft.add_edge(shape).map_err(LocalDefect::Full)?;
                    let at = if last { uses.len() } else { 0 };
                    uses.insert(at, EdgeUse::new(pole, Sense::Forward, at_rest.clone()));
                }
            }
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
    let loops = core::iter::once(uses).chain(loops.into_iter().flatten());
    let loops = loops.map(LoopRecord::new).collect();
    Ok(draft
        .edit_face(g, |rec| rec.loops = loops)
        .ok_or_else(|| absent(g.into()))?)
}

/// How far from a rim's vertex or arc a stop of the seam is still on it, in zones.
const ALLOWANCE: f64 = 0.5;

/// A place on a rim.
#[derive(Clone, Copy, Debug)]
enum Place {
    /// A vertex of it, and where that stands.
    Vertex(VertexId, Point3),
    /// A point inside an edge of it: the parameter and the point.
    Inside(EdgeId, f64, Point3),
}

impl Place {
    fn point(&self) -> Point3 {
        match self {
            Self::Vertex(_, p) | Self::Inside(_, _, p) => *p,
        }
    }
}

/// The place at `p` of the rim `uses`: the vertex nearest it, else the point of the nearest arc, each
/// to `within`. `None` where they do not come so near.
fn place_at<'u>(
    draft: &Draft,
    uses: impl IntoIterator<Item = &'u EdgeUse>,
    p: Point3,
    within: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<Place>, LocalError> {
    let mut corner: Option<(f64, Place)> = None;
    let mut near: Option<(f64, Place)> = None;
    for u in uses {
        meter.spend(1)?;
        let edge = draft.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
        for v in edge.geometry().ends {
            let at = draft.vertex(v).ok_or_else(|| absent(v.into()))?.point();
            let off = (at - p).length();
            if off <= within && corner.is_none_or(|(o, _)| off < o) {
                corner = Some((off, Place::Vertex(v, at)));
            }
        }
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } = &edge.geometry().shape
        else {
            continue;
        };
        let d = p - c.frame().origin();
        let (x, y) = (c.frame().x().as_vec(), c.frame().y().as_vec());
        let a = atan2(d.dot(y) * c.sense().sign(), d.dot(x));
        let t = interval.min() + (a - interval.min()).rem_euclid(core::f64::consts::TAU);
        let at = c.point(t);
        let off = (at - p).length();
        if off <= within && t < interval.max() && near.is_none_or(|(o, _)| off < o) {
            near = Some((off, Place::Inside(u.edge, t, at)));
        }
    }
    Ok(corner.or(near).map(|(_, place)| place))
}

#[cfg(test)]
mod tests;
