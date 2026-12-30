// Written for solidcorex. Apache-2.0.
//! The round at the foot of a boss, where an inward wall leaves no round at the boss's corner
//! (issue 2736).
//!
//! **The event.** The foot of a boss is rounded by `R`: a ball rolls round the boss on the flat it stands
//! on, and turns at each corner about the axis of the corner's upright round, of radius `r`, or about the
//! upright edge where that is sharp (`r = 0`). Its centre is `rho = r + R` from that axis. In the cavity of a
//! wall `w` the foot's round has the radius `d = R + w` about the same path, as the material is behind it.
//! From `w = r` on nothing is left of the upright round, and `d >= rho`: the tube about the corner's path
//! passes the axis. So the corner's round has no offset face by face, sharp corner or not, and cannot stay
//! where the upright round goes ([`crate::drop`]).
//!
//! **The geometry.** Every point of the cavity's foot is `d` from the path of the ball's centre. Beside the
//! boss's flat walls these are the cylinders of radius `d` about the path's lines. They run on past the
//! corner's axis and meet in a mitre, from the sharp upright of the cavity, at the height of the path, down
//! to the point `sqrt(d^2 - rho^2)` below the path on the axis. From there down the round about the corner's
//! arc lies between them: a piece of a spindle torus, with its tip in that point. For `d = rho` nothing is
//! left of the mitre and the tip is the end of the sharp upright.
//!
//! This is not the ball of radius `d` rolled round the cavity's sharp corner: that one turns about the
//! cavity's upright, not about the axis of the body's, and leaves the wall at the corner thicker than `w`.
//!
//! **How it is built.** The whole foot comes off the cavity's source with the upright rounds that go
//! ([`crate::drop::Dropped::feet`]), and the source is offset as any other. In the cavity the sharp foot is
//! rounded by `d`, mitred at the corners, and the tips are put in by the construction of a pocket's pinched
//! rim ([`crate::pinch::cornered`]), which has the same shape from its other side. An upright round that stays has its
//! corner's ring back by the rounding alone.
//!
//! **Which feet** ([`feet`]). Only one with such a corner between two flat walls, every round of it a
//! cylinder or a torus of one radius on one flat, beside a flat or a cylinder that stands square on it.
//! Read from the closed forms. Any other is left as it is, and the shell refuses it as before. What is made
//! is held to the path of the body's foot, round by round, and refused with `TopologyChanges` naming the
//! round where it is not that: a cavity with no room for the foot has another shape.

use std::collections::{BTreeMap, BTreeSet};

use scx_base::error::ErrorKind;
use scx_blend::{BlendAsk, BlendOptions, EdgeTurn, Size, TurnChoice, Voids};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, Origin, Origins, Use, Vertex, VertexId,
};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{SpindleView, Surface};

use crate::error::{OffsetError, OffsetUnsupported};
use crate::features::came_of;
use crate::join::{Offset, gate};
use crate::margin::outward_sign;
use crate::pinch::{NEAR, Tip, cornered, sharp_corner};

/// How far a unit normal may be off from square or parallel, as [`crate::pinch`] reads its corners.
const SQUARE: f64 = 1e-9;

/// The path of the centre of a foot's ball along one round.
#[derive(Debug, Clone, Copy)]
enum Path {
    /// Along a flat wall: a line through `at`, `out` the wall's outward normal.
    Line { at: Point3, out: Vec3 },
    /// About an upright round: a circle of radius `rho` about the axis through `centre`, the wall inside it,
    /// or outside where it is `hollow`.
    Ring {
        centre: Point3,
        rho: f64,
        hollow: bool,
    },
}

impl Path {
    /// A point at the height of the path.
    const fn level(self) -> Point3 {
        match self {
            Self::Line { at, .. } => at,
            Self::Ring { centre, .. } => centre,
        }
    }

    /// How far `p` is from the path, away from the wall, square to `down`.
    fn out_to(self, p: Point3, down: Vec3) -> f64 {
        match self {
            Self::Line { at, out } => (p - at).dot(out),
            Self::Ring {
                centre,
                rho,
                hollow,
            } => {
                let off = p - centre;
                let far = (off - down * off.dot(down)).length() - rho;
                if hollow { -far } else { far }
            }
        }
    }
}

/// A round of a foot that has its wall in the cavity too.
#[derive(Debug, Clone)]
struct Round {
    face: FaceId,
    /// The wall it runs along and the flat it stands on.
    walls: [FaceId; 2],
    path: Path,
}

/// A round about a corner that the wall leaves without an upright round.
#[derive(Debug, Clone)]
struct Corner {
    face: FaceId,
    /// The axis at the height of the path.
    centre: Point3,
    rho: f64,
    /// The outward normals of the two walls.
    out: [Vec3; 2],
}

/// The foot of a boss (module docs).
#[derive(Debug, Clone)]
pub(crate) struct Foot {
    rounds: Vec<Round>,
    corners: Vec<Corner>,
    /// The faces it ends on; none where it goes all round.
    ends: BTreeSet<FaceId>,
    /// Into the flat it stands on, unit.
    down: Vec3,
    radius: f64,
}

impl Foot {
    /// Its faces.
    pub(crate) fn faces(&self) -> impl Iterator<Item = FaceId> + '_ {
        let corners = self.corners.iter().map(|c| c.face);
        self.rounds.iter().map(|r| r.face).chain(corners)
    }
}

/// The feet of `body` with a corner that an inward wall leaves without an upright round (module docs,
/// **Which feet**): none of whose faces, nor of the walls beside it, is `opened`, where `dropped` are the
/// rounds the wall uses up.
// perf: every inward shell looks at each face once for a hollow torus; a foot's faces are walked once.
pub(crate) fn feet(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    dropped: &BTreeSet<FaceId>,
) -> Vec<Foot> {
    let mut seen = BTreeSet::new();
    let mut found = Vec::new();
    for face in body.faces() {
        if matches!(face.surface(), Surface::Torus(_))
            && !seen.contains(&face.id())
            && cornerless(body, face, dropped)
            && let Some(foot) = foot(body, face.id(), dropped, &mut seen)
        {
            let walls = (foot.rounds.iter()).flat_map(|r| r.walls);
            if !walls.chain(foot.faces()).any(|f| opened.contains(&f)) {
                found.push(foot);
            }
        }
    }
    found
}

/// The radius of `face` where it is a round with the material outside its ball.
fn hollow(face: Face<'_>) -> Option<f64> {
    let (radius, sense) = match face.surface() {
        Surface::Cylinder(s) => (s.radius(), s.sense()),
        Surface::Torus(s) => (s.minor(), s.sense()),
        _ => return None,
    };
    (sense.sign() * outward_sign(face) < 0.0).then(|| radius.mm())
}

/// Whether the hollow torus `face` ends in a point at its top, or on an upright round that is `dropped`.
fn cornerless(body: &Brep, face: Face<'_>, dropped: &BTreeSet<FaceId>) -> bool {
    hollow(face).is_some()
        && face.uses().any(|u| {
            matches!(u.edge().shape(), EdgeShape::Collapsed)
                || u.edge().fins().any(|n| {
                    let upright = |f: Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
                    dropped.contains(&n.face) && body.face(n.face).is_some_and(upright)
                })
        })
}

/// The one face across each edge of `face`, a pole and a seam left out; `None` where an edge has more
/// or none.
fn across(face: Face<'_>) -> Option<BTreeSet<FaceId>> {
    let mut out = BTreeSet::new();
    for u in face.uses() {
        let sides: Vec<FaceId> = u.edge().fins().map(|n| n.face).collect();
        let seam = sides.len() == 2 && sides.iter().all(|&f| f == face.id());
        if seam || matches!(u.edge().shape(), EdgeShape::Collapsed) {
            continue;
        }
        let mut others = sides.into_iter().filter(|&f| f != face.id());
        let (Some(other), None) = (others.next(), others.next()) else {
            return None;
        };
        out.insert(other);
    }
    Some(out)
}

/// The middle of `edge`; none of a pole.
fn middle(edge: Edge<'_>) -> Option<Point3> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    Some(curve.point(0.5 * (interval.min() + interval.max())))
}

/// The foot that the corner `start` is part of; `None` where a face of it is not one the module docs name.
/// Every round it comes to is `seen`: it is part of no other.
fn foot(
    body: &Brep,
    start: FaceId,
    dropped: &BTreeSet<FaceId>,
    seen: &mut BTreeSet<FaceId>,
) -> Option<Foot> {
    let tol = body.resolution().xsect().mm();
    let radius = hollow(body.face(start)?)?;
    let mut chain = BTreeMap::new();
    let mut stack = vec![start];
    while let Some(f) = stack.pop() {
        if chain.contains_key(&f) {
            continue;
        }
        seen.insert(f);
        let beside = across(body.face(f)?)?;
        let (rounds, walls): (BTreeSet<FaceId>, BTreeSet<FaceId>) =
            (beside.into_iter()).partition(|&n| {
                let radius_of = body.face(n).and_then(hollow);
                radius_of.is_some_and(|r| (r - radius).abs() <= tol)
            });
        stack.extend(rounds.iter().copied());
        chain.insert(f, (rounds, walls));
    }
    // The flat under the corner it was found by gives the height of the path.
    let Surface::Torus(torus) = body.face(start)?.surface() else {
        return None;
    };
    let level = torus.frame().origin();
    let down = (chain.get(&start)?.1.iter()).find_map(|&w| {
        let flat = scx_bodyq::outward_plane(body, w).ok()?;
        let above = (level - flat.point).dot(flat.outward);
        ((above - radius).abs() <= tol).then(|| -flat.outward)
    })?;
    let mut foot = Foot {
        rounds: Vec::new(),
        corners: Vec::new(),
        ends: BTreeSet::new(),
        down,
        radius,
    };
    let read = Reading {
        body,
        level,
        down,
        radius,
        tol,
    };
    for (&f, (rounds, walls)) in &chain {
        let face = body.face(f)?;
        let base = walls.iter().copied().find(|&w| read.is_base(w))?;
        if matches!(face.surface(), Surface::Torus(_)) && cornerless(body, face, dropped) {
            let mut beside = walls.iter().filter(|w| **w != base);
            if beside.any(|w| !dropped.contains(w)) {
                return None;
            }
            foot.corners.push(read.corner(face, base, rounds)?);
            continue;
        }
        let (wall, path) = (walls.iter().filter(|w| **w != base))
            .find_map(|&w| Some((w, read.along(face, w)?)))?;
        foot.ends
            .extend(walls.iter().filter(|w| **w != base && **w != wall));
        foot.rounds.push(Round {
            face: f,
            walls: [wall, base],
            path,
        });
    }
    Some(foot)
}

/// What the rounds of one foot are read against.
struct Reading<'b> {
    body: &'b Brep,
    /// A point at the height of the path.
    level: Point3,
    down: Vec3,
    radius: f64,
    tol: f64,
}

impl Reading<'_> {
    /// Whether the face `f` is the flat the foot stands on.
    fn is_base(&self, f: FaceId) -> bool {
        scx_bodyq::outward_plane(self.body, f).is_ok_and(|p| {
            p.outward.dot(self.down) <= SQUARE - 1.0
                && ((self.level - p.point).dot(p.outward) - self.radius).abs() <= self.tol
        })
    }

    /// Whether `p` is at the height of the path.
    fn is_level(&self, p: Point3) -> bool {
        (p - self.level).dot(self.down).abs() <= self.tol
    }

    /// The path of the round `face` along the wall `w`; `None` where it does not run along it.
    fn along(&self, face: Face<'_>, w: FaceId) -> Option<Path> {
        let near = |a: f64, b: f64| (a - b).abs() <= self.tol;
        match face.surface() {
            Surface::Cylinder(round) => {
                let (at, along) = (round.frame().origin(), round.frame().z().as_vec());
                let wall = scx_bodyq::outward_plane(self.body, w).ok()?;
                let out = wall.outward;
                (along.dot(self.down).abs() <= SQUARE
                    && out.dot(self.down).abs() <= SQUARE
                    && out.dot(along).abs() <= SQUARE
                    && self.is_level(at)
                    && near((at - wall.point).dot(out), self.radius))
                .then_some(Path::Line { at, out })
            }
            Surface::Torus(round) => {
                let centre = self.about(round.frame(), None)?;
                let wall = self.body.face(w)?;
                let Surface::Cylinder(upright) = wall.surface() else {
                    return None;
                };
                self.about(upright.frame(), Some(centre))?;
                let hollow = upright.sense().sign() * outward_sign(wall) < 0.0;
                let (rho, r) = (round.major().mm(), upright.radius().mm());
                let away = if hollow { r - rho } else { rho - r };
                near(away, self.radius).then_some(Path::Ring {
                    centre,
                    rho,
                    hollow,
                })
            }
            _ => None,
        }
    }

    /// Where the axis of `frame`, square to the foot's flat, is at the height of the path: its origin, or
    /// `centre` where that is given and on it.
    fn about(&self, frame: &Frame, centre: Option<Point3>) -> Option<Point3> {
        let square = frame.z().as_vec().dot(self.down).abs() >= 1.0 - SQUARE;
        let Some(centre) = centre else {
            let at = frame.origin();
            return (square && self.is_level(at)).then_some(at);
        };
        let off = frame.origin() - centre;
        let off = (off - self.down * off.dot(self.down)).length();
        (square && off <= self.tol).then_some(centre)
    }

    /// The corner `face` over `base` between the two `rounds` beside it, each along a flat wall.
    fn corner(&self, face: Face<'_>, base: FaceId, rounds: &BTreeSet<FaceId>) -> Option<Corner> {
        let Surface::Torus(torus) = face.surface() else {
            return None;
        };
        let centre = self.about(torus.frame(), None)?;
        let rho = torus.major().mm();
        let out = |f: FaceId| {
            let round = self.body.face(f)?;
            let path = across(round)?
                .into_iter()
                .find_map(|w| self.along(round, w))?;
            let Path::Line { out, .. } = path else {
                return None;
            };
            // the line goes past the axis as far off as the arc
            let far = -path.out_to(centre, self.down);
            ((far - rho).abs() <= self.tol).then_some(out)
        };
        let mut two = rounds.iter().map(|&f| out(f));
        let (Some(a), Some(b), None) = (two.next(), two.next(), two.next()) else {
            return None;
        };
        let out = [a?, b?];
        // the arc is the short way round, between the two walls
        let along = out[0] + out[1];
        let on_base = |e: &Edge<'_>| e.fins().any(|n| n.face == base);
        let short = (face.uses().map(Use::edge).filter(on_base))
            .all(|e| middle(e).is_some_and(|at| (at - centre).dot(along) > 0.0));
        (out[0].dot(out[1]) > -1.0 + 1e-6 && short).then_some(Corner {
            face: face.id(),
            centre,
            rho,
            out,
        })
    }
}

/// The refusal of a foot whose `rounds` have no place in the cavity.
fn no_place(rounds: impl IntoIterator<Item = FaceId>) -> OffsetError {
    OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
        faces: rounds.into_iter().collect(),
        cause: None,
    })
}

/// The cavity `made` of a body without its `feet`, under a wall of `wall` mm, with each foot put back
/// (module docs, **How it is built**). The changes of `made` run from the body with its feet.
///
/// # Errors
///
/// `TopologyChanges` naming the rounds that have no place, [`OffsetError::Reblend`] where the rounding was
/// stopped, ran out of work or failed, and the gate's.
pub(crate) fn put_back(
    mut made: Done<Offset>,
    feet: &[Foot],
    wall: f64,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    for foot in feet {
        made = rounded(made, foot, foot.radius + wall, cx)?;
    }
    if !feet.is_empty() {
        gate(&mut made.body, cx)?;
    }
    Ok(made)
}

/// [`put_back`] of one foot, of the radius `d` in the cavity.
fn rounded(
    made: Done<Offset>,
    foot: &Foot,
    d: f64,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let near = NEAR * made.body.resolution().xsect().mm();
    let of = edges(&made, foot, d, near)?;
    // Under a mitre as short as `near` the ball turned about the sharp upright is the corner: its axis is
    // off by about `near^2 / (d + rho)`.
    let mitred = |c: &&Corner| d > c.rho && (d - c.rho) * (d + c.rho) > near * near;
    let mut turns = Vec::new();
    for c in foot.corners.iter().filter(mitred) {
        let sharp = sharp_corner(c.centre, c.rho - d, c.out[0], c.out[1]) + foot.down * d;
        let at = |e: EdgeId| -> Option<EdgeTurn> {
            let edge = made.body.edge(e)?;
            let v = [edge.start(), edge.end()]
                .into_iter()
                .find(|v| v.point().distance(sharp) <= near)?;
            Some(EdgeTurn {
                edge: e,
                turn: TurnChoice::Mitre,
                group: 0,
                vertex: Some(v.id()),
            })
        };
        let two: Vec<EdgeTurn> = of.keys().filter_map(|&e| at(e)).collect();
        if two.len() != 2 {
            return Err(no_place([c.face]));
        }
        turns.extend(two);
    }
    let ask = BlendAsk {
        edges: of.keys().copied().collect(),
        size: Size::Radius(Length::from_mm(d)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        voids: Voids::Keep,
        edge_turns: turns,
        ..BlendOptions::default()
    };
    // A foot that has no room says so of the body's rounds: the edges here are the cavity's.
    let blend =
        scx_blend::blend_step(&made.body, &[ask], &opts, cx).map_err(|e| match e.kind() {
            ErrorKind::Refused | ErrorKind::Unsupported => no_place(foot.faces()),
            _ => OffsetError::Reblend(e),
        })?;
    let edge_of: BTreeMap<FaceId, EdgeId> =
        (blend.made.iter()).map(|m| (m.face(), m.edge())).collect();
    let mut came = BTreeMap::new();
    for &(f, _) in &blend.done.changes.faces.created {
        let Some(face) = blend.done.body.face(f) else {
            continue;
        };
        let round = edge_of.get(&f).and_then(|e| of.get(e)).copied();
        match foot.whose(face.surface(), round, d, near) {
            Some(whose) => {
                came.insert(f, whose);
            }
            // (a face made of no edge is a corner's, or a wall cut again)
            None if edge_of.contains_key(&f) => return Err(no_place(round)),
            None => {}
        }
    }
    let kept: BTreeSet<FaceId> = came.values().copied().collect();
    let turned = foot.corners.iter().filter(|c| !mitred(c)).map(|c| c.face);
    let all = foot.rounds.iter().map(|r| r.face).chain(turned);
    let gone: Vec<FaceId> = all.filter(|f| !kept.contains(f)).collect();
    if !gone.is_empty() {
        return Err(no_place(gone));
    }
    let mut out = made.then(blend.done.kind());
    named(&mut out, &came);
    let tips: Vec<(FaceId, Tip)> = (foot.corners.iter().filter(mitred))
        .map(|c| {
            let ends = c.out.map(|n| c.centre + n * c.rho);
            let tip = Tip {
                centre: c.centre,
                out: foot.down,
                ends,
                rho: c.rho,
            };
            (c.face, tip)
        })
        .collect();
    if tips.is_empty() {
        return Ok(out);
    }
    let shapes: Vec<Tip> = tips.iter().map(|t| t.1).collect();
    let Some((body, changes, faces)) = cornered(&out.body, &shapes, d, *cx.doc, cx.stop) else {
        if cx.stop.is_set() {
            return Err(OffsetError::Stopped);
        }
        return Err(no_place(tips.iter().map(|t| t.0)));
    };
    let came = faces.into_iter().zip(tips.iter().map(|t| t.0)).collect();
    let mut out = out.then(Done::new(body, changes, Report::empty(0)));
    named(&mut out, &came);
    Ok(out)
}

/// The edges of the cavity `made` that the foot runs along, each with the round of the body it is of: those
/// between its two walls, where they meet `d` behind and below the path.
///
/// # Errors
///
/// `TopologyChanges` naming a round with no such edge, or one that stops where the foot does not end.
fn edges(
    made: &Done<Offset>,
    foot: &Foot,
    d: f64,
    near: f64,
) -> Result<BTreeMap<EdgeId, FaceId>, OffsetError> {
    let mut now: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    for f in made.body.faces().map(Face::id) {
        for o in came_of(&made.changes, f) {
            if let Origin::Face(x) | Origin::Offset(Entity::Face(x)) = o {
                now.entry(x).or_default().insert(f);
            }
        }
    }
    let is_of = |f: FaceId, x: FaceId| now.get(&x).is_some_and(|now| now.contains(&f));
    let mut of = BTreeMap::new();
    let mut last: BTreeMap<VertexId, Vec<FaceId>> = BTreeMap::new();
    for r in &foot.rounds {
        let before = of.len();
        for e in made.body.edges() {
            let sides: Vec<FaceId> = e.fins().map(|n| n.face).collect();
            let &[a, b] = sides.as_slice() else { continue };
            let [wall, base] = r.walls;
            if !(is_of(a, wall) && is_of(b, base) || is_of(b, wall) && is_of(a, base)) {
                continue;
            }
            let Some(at) = middle(e) else { continue };
            let below = (at - r.path.level()).dot(foot.down);
            if (r.path.out_to(at, foot.down) + d).abs() <= near && (below - d).abs() <= near {
                of.insert(e.id(), r.face);
                for v in [e.start().id(), e.end().id()] {
                    last.entry(v).or_default().push(r.face);
                }
            }
        }
        if of.len() == before {
            return Err(no_place([r.face]));
        }
    }
    for (v, rounds) in last {
        let ends = || {
            let faces = (made.body.vertex(v).into_iter()).flat_map(Vertex::edges);
            let mut faces = faces.flat_map(|e| e.fins().map(|n| n.face).collect::<Vec<_>>());
            faces.any(|f| foot.ends.iter().any(|&x| is_of(f, x)))
        };
        if rounds.len() != 2 && !ends() {
            return Err(no_place(rounds));
        }
    }
    Ok(of)
}

impl Foot {
    /// The round of the body whose offset the face on `made` is, `d` about its path, where it is the one
    /// made of the edge of `round` or a corner's about its sharp upright; `None` where it is neither.
    fn whose(&self, made: &Surface, round: Option<FaceId>, d: f64, near: f64) -> Option<FaceId> {
        let square = |z: Vec3| z.dot(self.down).abs();
        let level = |p: Point3, at: Point3| (p - at).dot(self.down).abs() <= near;
        let is = |a: Length, b: f64| (a.mm() - b).abs() <= near;
        let ring = |frame: &Frame, major: Length, minor: Length, centre: Point3, rho: f64| {
            is(minor, d)
                && is(major, rho)
                && square(frame.z().as_vec()) >= 1.0 - SQUARE
                && frame.origin().distance(centre) <= near
        };
        let along = |r: &&Round| match (made, r.path) {
            (Surface::Cylinder(s), Path::Line { at, out }) => {
                let (o, z) = (s.frame().origin(), s.frame().z().as_vec());
                is(s.radius(), d)
                    && square(z) <= SQUARE
                    && z.dot(out).abs() <= SQUARE
                    && level(o, at)
                    && r.path.out_to(o, self.down).abs() <= near
            }
            (Surface::Torus(s), Path::Ring { centre, rho, .. }) => {
                ring(s.frame(), s.major(), s.minor(), centre, rho)
            }
            // (about a wall that goes in, the tube may pass the axis on its far side)
            (Surface::Procedural(_), Path::Ring { centre, rho, .. }) => SpindleView::of(made)
                .is_some_and(|s| ring(s.frame(), s.major(), s.minor(), centre, rho)),
            _ => false,
        };
        let turned = |c: &&Corner| {
            let sharp = sharp_corner(c.centre, c.rho - d, c.out[0], c.out[1]);
            matches!(made, Surface::Torus(s) if ring(s.frame(), s.major(), s.minor(), sharp, d))
        };
        let mut rounds = self.rounds.iter().filter(|r| Some(r.face) == round);
        (rounds.find(along).map(|r| r.face))
            .or_else(|| self.corners.iter().find(turned).map(|c| c.face))
    }
}

/// Says in the changes of `made` that each face of `came` is the offset of the body's round beside it.
fn named(made: &mut Done<Offset>, came: &BTreeMap<FaceId, FaceId>) {
    for (f, origins) in &mut made.changes.faces.created {
        if let Some(&round) = came.get(f) {
            *origins = Origins::new(vec![Origin::Offset(Entity::Face(round))]);
        }
    }
}
