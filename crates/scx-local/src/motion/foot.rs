// Written for solidcorex. Apache-2.0.
//! The rounds that go with a flat face moved straight (row PF11620): a rib's wall or the floor
//! beside it takes the round at the rib's foot along, both ways, as the pin's `transform_face`
//! does (`moved_with_fillets`, #37981 and #42585) and as `scx_offset::direct` does for the same face.
//!
//! The pin takes the round off, moves the face and rolls the round again. A round between the moved
//! flat face and a wall that stays is the same round slid along that wall, so here it is moved,
//! not made again: one translation puts the face on its new plane and leaves every such wall on
//! its own surface ([`Slid::by`], [`leaves`]). The replacement then carries the round with both its tangent
//! edges ([`Carry::still`](crate::replace::Carry)).
//!
//! A round goes along where all of this holds:
//! - it is on the outer side of the moved plane, in an inside corner, or it is on an outside edge and curved
//!   along that edge: the round on a boss's rim or at a bore's mouth (row PF11991, #2695), and with it the
//!   straight rounds beside the same patch of moved faces. Where the pin leaves such a round standing, with a pit inside it,
//!   here it keeps its radius at the new height (decision D214). Where all the rounds on outside edges are
//!   straight they stay, and the face meets them or steps off them (`beside_round`, PF1430), as the pin's stay;
//! - it is tangent to the moved face along a rail of its own, and to another face, its wall, along
//!   another. One that rests on a sharp edge, or whose other side is parallel to the moved
//!   face (a slot's round end) or a curved wall along the round (a drawn profile's next arc) is no round
//!   between two walls, and is met as before. One that runs into a round bent the other way is
//!   [`super::s_foot`]'s.
//!
//! A piece of such a round that a cut has parted from the flat goes along as well ([`loose`]).
//!
//! What a round runs into goes along too where it is tangent to it and the map would move it off
//! its own surface: the ball in a corner, the round of the next edge.
//!
//! A wall such a round rests on stays, all of them where there are more: none is ever taken along as
//! what the round runs into.
//!
//! Tangent is always shown, never taken for granted ([`Joint`]): where it can't be told whether a face
//! belongs to the round, the move is refused by name, for one answer tears the round and the other
//! moves a face nobody asked for.
//!
//! Where no one translation does it but each round is about one axis with its face and its wall (a cone), it is
//! rolled on along that wall: the torus of the same tube that touches both again ([`Goes::Onto`]). What it runs into must be
//! met at an edge, for instance the flat side of half a cone.
//!
//! Where that does not do it either (walls that lean differently on both sides of the face, a wall that
//! is a ball), the round would have to be rolled again, which this crate does not do:
//! [`MoveRefusal::TouchesBlend`](super::MoveRefusal::TouchesBlend) names it.

mod loose;

use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use scx_base::union_find::Sets;
use scx_bodyq::{BodyqError, Tangency, tangent_all_along, tangent_as_stored};
use scx_boolean::{BooleanError, with_rounds};
use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_curve::{Circle, Curve, Curve2, CurveError};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::expansion::{Expansion, cross3, dot3, vec3};
use scx_num::frame::Frame;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::tol::rounding_of_copies;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface, Torus, same_surface};

use super::TANGENT_ANGLE;
use super::unread::pay;
use crate::blend::{is_rail, stored_supports};
use crate::draft::out_side;
use crate::error::{LocalDefect, LocalError};
use crate::replace::absent;

/// The most the normals may differ across a smooth edge of a net that is no plane, cylinder, cone
/// or ball, radians: its edges are fitted, so they are tangent to that, not to [`TANGENT_ANGLE`]. A
/// break of a thousandth in ten is within it, so it only refuses a round, never carries one ([`Joint::Open`]).
const NET_ANGLE: f64 = 1.0e-4;

/// The least sine between a new condition on the translation and those before it for it to be one of
/// its own: nearer than that the walls are parallel to the moved face, or say the same.
const APART: f64 = 1.0e-6;

/// The rounds beside the faces moved, and how they go with them.
pub(super) struct Foot {
    /// The rounds, and what they run into, none of them asked for.
    pub(super) rounds: BTreeSet<FaceId>,
    /// `None` where a round would have to be made again, or is not shown to be one: the move is refused
    /// ([`MoveRefusal::TouchesBlend`](super::MoveRefusal::TouchesBlend)) unless the faces pass or close on the way so that no round goes along.
    pub(super) slid: Option<Slid>,
    /// The body with its nets read as the planes and cylinders they are, where it has such nets.
    pub(super) read: Option<Brep>,
}

/// How the faces moved take their rounds along.
pub(super) struct Slid {
    /// The faces beside the rounds that stay on their own surfaces.
    pub(super) still: BTreeSet<FaceId>,
    /// Where the rounds go.
    pub(super) by: Goes,
}

/// Where the rounds go.
pub(super) enum Goes {
    /// All by one translation, which puts each moved plane where it was asked to.
    By(Vec3),
    /// Each onto the torus of its own tube that touches the moved plane and its wall, a cone or a cylinder
    /// about the same axis: a cone is narrower further up, and so is the round.
    Onto(Vec<(FaceId, Surface)>),
}

/// The rounds beside the flat faces among `moved` that go with them when they move by `t` (module docs); `None`
/// where there is none.
///
/// A round is taken along only where both its rails are shown to be tangent ([`Joint::Smooth`]).
///
/// perf: one unit for each use of a moved flat face and each fin across it, and where a curved face
/// is among them for each edge of its outline; then the tangency of each edge between the two. A body
/// with a net there, or beside that face, is read as its planes, cylinders and tori first, for the answer
/// alone.
///
/// # Errors
///
/// The budget's end and a stop; a surface that can't be read or moved.
pub(super) fn foot(
    body: &Brep,
    moved: &BTreeSet<FaceId>,
    t: Vec3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Foot>, LocalError> {
    let flat = |f: FaceId| matches!(kind(body, f), Some(Surface::Plane(_)));
    let net = |f: FaceId| matches!(kind(body, f), Some(Surface::Nurbs(_)));
    // The edges between a moved face and one that stays, neither of them known to be a plane beside a plane.
    let mut beside: BTreeMap<(FaceId, FaceId), BTreeSet<EdgeId>> = BTreeMap::new();
    for &m in moved.iter().filter(|&&m| flat(m) || net(m)) {
        for u in body.face(m).ok_or_else(|| absent(m.into()))?.uses() {
            pay(budget, cx.stop)?;
            let e = u.edge();
            if let [a, b] = fins(&e, budget, cx.stop)?[..] {
                let r = if a == m { b } else { a };
                if !(moved.contains(&r) || flat(m) && flat(r)) {
                    beside.entry((m, r)).or_default().insert(e.id());
                }
            }
        }
    }
    let near = loose::near(body, moved, budget, cx.stop)?;
    if beside.is_empty() && near.is_empty() {
        return Ok(None);
    }
    // The wall a round rests on may be a net too, beside a moved plane that is none.
    let mut nets: BTreeSet<FaceId> = beside.keys().flat_map(|&(m, r)| [m, r]).collect();
    nets.retain(|&f| net(f));
    let mut curved: BTreeSet<FaceId> = beside.keys().map(|k| k.1).filter(|&r| !flat(r)).collect();
    curved.extend(&near);
    let read = on_rounds(body, moved, (curved, nets), budget, cx)?;
    let mut at = Reading::new(read.as_ref().unwrap_or(body), budget, cx);
    let zone = body.resolution().zone().mm();

    let mut asks = Asks::default();
    let mut rounds = BTreeSet::new();
    let mut resting = BTreeSet::new();
    let mut slides = true;
    // The rounds on outside edges, and whether any of them goes: those beside one patch of moved faces do all
    // or none, for a rim of arcs and straight edges is one rim ([`Reading::following`]).
    let mut rims: Vec<(FaceId, FaceId, &BTreeSet<EdgeId>, &Plane, Vec3)> = Vec::new();
    let mut follow = false;
    // The rounds that go, each with the moved planes it is tangent to and its walls there.
    let mut rings: BTreeMap<FaceId, Vec<Ring<'_>>> = BTreeMap::new();
    for (&(m, r), rails) in &beside {
        pay(at.budget, cx.stop)?;
        let Surface::Plane(p) = at.surface(m)? else {
            continue;
        };
        // A stored blend's rail is its definition's to say ([`super::touches_blend`]).
        if matches!(at.surface(r)?, Surface::Plane(_)) || stored_supports(body, r).is_some() {
            continue;
        }
        let Some(out) = out_side(at.body, m)? else {
            continue;
        };
        let n = p.frame().z().as_vec() * out;
        if goes(n, t).mag() <= zone {
            continue;
        }
        if !at.above(r, p.frame().origin(), n)? {
            follow = follow || rolls_along(at.surface(r)?) && at.rail(r, rails)?.is_some();
            rims.push((m, r, rails, p, n));
            continue;
        }
        let Some(rail) = at.rail(r, rails)? else {
            continue;
        };
        let Some(across) = at.walls(r, m, n, moved)? else {
            continue;
        };
        rings.entry(r).or_default().push(Ring {
            plane: p,
            shown: rail && across.shown,
            walls: across.all.clone(),
        });
        slides = slides && rail && across.shown && !across.rolled;
        asks.walls.extend(across.slid);
        resting.extend(across.stay);
        rounds.insert(r);
    }
    let mut tangent = Vec::new();
    for (m, r, rails, p, n) in rims.into_iter().filter(|_| follow) {
        pay(at.budget, cx.stop)?;
        if let Some(rail) = at.rail(r, rails)? {
            tangent.push((m, r, rail, p, n));
        }
    }
    let pairs: Vec<(FaceId, FaceId)> = tangent.iter().map(|x| (x.0, x.1)).collect();
    let follow = at.following(moved, &pairs)?;
    for (m, r, rail, p, n) in tangent {
        pay(at.budget, cx.stop)?;
        if !follow.contains(&r) {
            continue;
        }
        rounds.insert(r);
        // One that is no round between two walls can't go, and is not left behind either.
        let Some(across) = at.walls(r, m, n, moved)? else {
            slides = false;
            rings.entry(r).or_default().push(Ring {
                plane: p,
                shown: false,
                walls: Vec::new(),
            });
            continue;
        };
        rings.entry(r).or_default().push(Ring {
            plane: p,
            shown: rail && across.shown,
            walls: across.all.clone(),
        });
        slides = slides && rail && across.shown && !across.rolled;
        asks.walls.extend(across.slid);
        resting.extend(across.stay);
    }
    let mut alone = BTreeSet::new();
    for l in loose::loose(&mut at, moved, &near)? {
        let (m, r) = (l.on, l.round);
        let (Surface::Plane(p), Some(out)) = (at.surface(m)?, out_side(at.body, m)?) else {
            continue;
        };
        let n = p.frame().z().as_vec() * out;
        if goes(n, t).mag() <= zone {
            continue;
        }
        rounds.insert(r);
        slides = slides && l.told;
        let mut ring = Ring {
            plane: p,
            shown: false,
            walls: Vec::new(),
        };
        if let Some(across) = at.walls(r, m, n, moved)? {
            ring.shown = l.told && across.shown;
            ring.walls.clone_from(&across.all);
            slides = slides && across.shown && !across.rolled;
            asks.walls.extend(across.slid);
            resting.extend(across.stay);
        } else {
            alone.insert(r);
        }
        rings.entry(r).or_default().push(ring);
    }
    if rounds.is_empty() {
        return Ok(None);
    }
    // A piece that has lost its wall too is a round's where the rest of the same round goes.
    for &r in &alone {
        slides = slides && at.goes_on(r, &rounds, &alone)?;
    }
    for &m in moved {
        pay(at.budget, cx.stop)?;
        match at.surface(m)? {
            Surface::Plane(p) => {
                asks.moved.push(p.frame().z().as_vec());
            }
            _ => asks.whole = true,
        }
    }
    let by = asks.translation(t, zone).filter(|_| slides);
    let slid = match by {
        Some(by) => {
            let still = at.taken(moved, &mut rounds, &resting, by)?;
            still.map(|still| Slid {
                still,
                by: Goes::By(by),
            })
        }
        None => at.rolled(moved, &rings, &resting, t)?,
    };
    Ok(Some(Foot { rounds, slid, read }))
}

/// Whether a round on an outside edge, `on`, is curved along the edge, so that the moved flat could neither cut
/// it along another rim nor step off it: it goes with the flat, and the straight ones of the same rim with it.
const fn rolls_along(on: &Surface) -> bool {
    matches!(on, Surface::Torus(_))
}

/// `body` with the nets `nets`, those of `curved` and those beside them read as the surfaces they are, and the nets
/// among `moved` with them; `None` where there are none, or none is read.
fn on_rounds(
    body: &Brep,
    moved: &BTreeSet<FaceId>,
    (curved, mut nets): (BTreeSet<FaceId>, BTreeSet<FaceId>),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Brep>, LocalError> {
    let net = |f: FaceId| matches!(kind(body, f), Some(Surface::Nurbs(_)));
    if !curved.is_empty() {
        nets.extend(moved.iter().copied().filter(|&m| net(m)));
    }
    for r in curved {
        for u in body.face(r).ok_or_else(|| absent(r.into()))?.uses() {
            pay(budget, cx.stop)?;
            let across = fins(&u.edge(), budget, cx.stop)?;
            nets.extend(across.into_iter().filter(|&f| net(f)));
        }
    }
    if nets.is_empty() {
        return Ok(None);
    }
    // A round about an axis is a torus, which only the reading for rounds writes as one (#3891).
    with_rounds(body, &nets, cx.doc, cx.settings.proofs, budget, cx.stop).map_err(|e| match e {
        BooleanError::Cancelled => LocalError::Stopped,
        e => LocalError::Boolean(e),
    })
}

/// The pieces of round that a cut has parted from the flats among `moved` ([`loose`]), whether or not they can
/// go with them.
///
/// # Errors
///
/// As [`foot`].
pub(super) fn parted(
    body: &Brep,
    moved: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<BTreeSet<FaceId>, LocalError> {
    let near = loose::near(body, moved, budget, cx.stop)?;
    if near.is_empty() {
        return Ok(near);
    }
    let read = on_rounds(body, moved, (near.clone(), BTreeSet::new()), budget, cx)?;
    let mut at = Reading::new(read.as_ref().unwrap_or(body), budget, cx);
    let found = loose::loose(&mut at, moved, &near)?;
    Ok(found.into_iter().map(|l| l.round).collect())
}

/// Whether each of `rounds`, tangent to one of the flats `moved`, goes with it as [`foot`] has it: those in the
/// inside corners, which rise from it on its outer side, and those on outside edges that go with their patch
/// of moved faces ([`Reading::following`]).
pub(super) fn all_go(
    body: &Brep,
    moved: &BTreeSet<FaceId>,
    rounds: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, LocalError> {
    let mut at = Reading::new(body, budget, cx);
    let mut rims = Vec::new();
    for &m in moved {
        pay(at.budget, cx.stop)?;
        let (Surface::Plane(p), Some(out)) = (at.surface(m)?, out_side(body, m)?) else {
            return Ok(false);
        };
        let n = p.frame().z().as_vec() * out;
        let outline = at.outline(m)?;
        let mut asked = BTreeSet::new();
        for &r in outline.sides.iter().flat_map(|s| &s.fins) {
            pay(at.budget, cx.stop)?;
            if rounds.contains(&r) && asked.insert(r) && !at.above(r, p.frame().origin(), n)? {
                rims.push((m, r));
            }
        }
    }
    let follow = at.following(moved, &rims)?;
    for (_, r) in &rims {
        pay(at.budget, cx.stop)?;
        if !follow.contains(r) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether every face of `faces` is the floor of a pocket: each face beside it rises from it on its outer
/// side. Moved out through the far side it leaves a through hole, and its rounds a ledge round that
/// (#36367), as the pin's.
pub(super) fn are_floors(
    body: &Brep,
    faces: &[FaceId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, LocalError> {
    let mut at = Reading::new(body, budget, cx);
    for &m in faces {
        pay(at.budget, cx.stop)?;
        let (Surface::Plane(p), Some(out)) = (at.surface(m)?, out_side(body, m)?) else {
            return Ok(false);
        };
        let n = p.frame().z().as_vec() * out;
        let outline = at.outline(m)?;
        let mut asked = BTreeSet::from([m]);
        for &r in outline.sides.iter().flat_map(|s| &s.fins) {
            pay(at.budget, cx.stop)?;
            if asked.insert(r) && !at.above(r, p.frame().origin(), n)? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

fn kind(body: &Brep, f: FaceId) -> Option<&Surface> {
    body.face(f).map(scx_brep::Face::surface)
}

/// The faces across `e`, a unit each.
fn fins(e: &Edge<'_>, budget: &mut Budget, stop: &Stop) -> Result<Vec<FaceId>, LocalError> {
    let mut across = Vec::with_capacity(2);
    for f in e.fins() {
        pay(budget, stop)?;
        across.push(f.face);
    }
    Ok(across)
}

/// How far `v` goes along the unit vector `n`: of the stored numbers, multiplied out exactly and
/// rounded once. Far along a wall the products are large and cancel, and what a plain sum of them
/// loses is as much as the zone.
fn goes(n: Vec3, v: Vec3) -> Ivl {
    Expansion::height(Point3::ORIGIN, n, Point3::ORIGIN + v)
}

/// The most a translation by `v` takes `s` off itself, mm: the one measure of whether a wall stays,
/// for the translation sought and for what it runs into. A cylinder's is how far its axis moves
/// aside, whatever frame it is written on ([`scx_surface::same_surface`] reads the same). A net and
/// a procedural surface are only themselves as recorded, so any move takes them off, and none is
/// moved to see it.
fn leaves(s: &Surface, v: Vec3) -> f64 {
    match s {
        Surface::Plane(p) => goes(p.frame().z().as_vec(), v).mag(),
        Surface::Cylinder(c) => {
            let z = vec3(c.frame().z().as_vec());
            let aside = cross3(&vec3(v), &z);
            let square = dot3(&aside, &aside).enclosure() / dot3(&z, &z).enclosure();
            square.sqrt().mag()
        }
        Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_) => norm3_upper([v.x, v.y, v.z]),
        // A net, a procedural surface.
        _ => f64::INFINITY,
    }
}

/// What the translation is held to.
#[derive(Default)]
struct Asks<'a> {
    /// The walls that stay on their own surfaces: planes and cylinders.
    walls: Vec<&'a Surface>,
    /// The moved planes' normals: it goes as far along each as the move asked for.
    moved: Vec<Vec3>,
    /// A moved face is no plane: it is the translation asked for, or none.
    whole: bool,
}

impl Asks<'_> {
    /// The translation asked for, `t`, where it does all this; else the shortest one that does,
    /// each within `zone` ([`leaves`]).
    fn translation(&self, t: Vec3, zone: f64) -> Option<Vec3> {
        let to = Point3::ORIGIN + t;
        let holds = |v: Vec3, off: f64| {
            let short = |&n: &Vec3| Expansion::height(to, n, Point3::ORIGIN + v).mag() <= off;
            self.walls.iter().all(|s| leaves(s, v) <= off) && self.moved.iter().all(short)
        };
        // The rounding of a wall's normal, over the move: a wall `t` leans off by more is slid along.
        // However long the move, no wall is left by more than the zone.
        if holds(t, (1.0e-12 * t.length()).min(zone)) {
            return Some(t);
        }
        if self.whole {
            return None;
        }
        let mut asked: Vec<(Vec3, f64)> = Vec::new();
        for s in &self.walls {
            match s {
                Surface::Plane(p) => asked.push((p.frame().z().as_vec(), 0.0)),
                // Two directions to solve for; the one distance of its axis is what it is held to.
                Surface::Cylinder(c) => {
                    let f = c.frame();
                    asked.extend([(f.x().as_vec(), 0.0), (f.y().as_vec(), 0.0)]);
                }
                _ => return None,
            }
        }
        asked.extend(self.moved.iter().map(|&n| (n, goes(n, t).mid())));
        let mut basis: Vec<(Vec3, f64)> = Vec::new();
        for (n, d) in asked {
            let mut rest = n;
            for &(b, _) in &basis {
                rest = rest - b * b.dot(rest);
            }
            let far = d - basis.iter().map(|&(b, c)| b.dot(n) * c).sum::<f64>();
            let size = rest.length();
            if size > APART {
                basis.push((rest * (1.0 / size), far / size));
            }
        }
        let v = basis.iter().fold(Vec3::ZERO, |v, &(b, c)| v + b * c);
        (v.is_finite() && holds(v, zone)).then_some(v)
    }
}

/// What a round rests on across from a moved face.
#[derive(Default)]
struct Across<'a> {
    /// The planes and cylinders it slides along.
    slid: Vec<&'a Surface>,
    /// The faces it is tangent to along it that are not moved: they stay where they are.
    stay: Vec<FaceId>,
    /// Their surfaces.
    all: Vec<&'a Surface>,
    /// One of them is no plane and no cylinder: the round can't slide along it.
    rolled: bool,
    /// A wall is shown to be tangent, not only not told.
    shown: bool,
}

/// A round that goes, beside one moved plane.
struct Ring<'a> {
    /// The plane.
    plane: &'a Plane,
    /// It is shown to be tangent to that and to a wall.
    shown: bool,
    /// The surfaces it rests on that stay.
    walls: Vec<&'a Surface>,
}

/// How two faces meet across an edge.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Joint {
    /// Shown to be tangent all along it: only this takes a face along.
    Smooth,
    /// Not told, or a net tangent within [`NET_ANGLE`] only: that takes nothing along, and leaves
    /// nothing behind unsaid either.
    Open,
    /// Shown not to be tangent, or with no two faces to compare.
    Sharp,
}

/// An edge of a face's outline, and the faces across it.
struct Side<'a> {
    edge: Edge<'a>,
    fins: Vec<FaceId>,
}

/// A face's outline, each edge once, and the ends and middles of its edges.
struct Outline<'a> {
    sides: Vec<Side<'a>>,
    points: Vec<Point3>,
}

/// The body as its planes and cylinders, for the reads above: each outline and each edge's joint is
/// read once.
struct Reading<'a, 'b, 'c> {
    body: &'a Brep,
    budget: &'b mut Budget,
    cx: &'b Cx<'c>,
    outlines: BTreeMap<FaceId, Rc<Outline<'a>>>,
    joints: BTreeMap<EdgeId, Joint>,
}

impl<'a, 'b, 'c> Reading<'a, 'b, 'c> {
    const fn new(body: &'a Brep, budget: &'b mut Budget, cx: &'b Cx<'c>) -> Self {
        Self {
            body,
            budget,
            cx,
            outlines: BTreeMap::new(),
            joints: BTreeMap::new(),
        }
    }

    fn surface(&self, f: FaceId) -> Result<&'a Surface, LocalError> {
        kind(self.body, f).ok_or_else(|| absent(f.into()))
    }

    fn outline(&mut self, f: FaceId) -> Result<Rc<Outline<'a>>, LocalError> {
        if let Some(read) = self.outlines.get(&f) {
            return Ok(Rc::clone(read));
        }
        let mut read = Outline {
            sides: Vec::new(),
            points: Vec::new(),
        };
        let mut seen = BTreeSet::new();
        for u in self.body.face(f).ok_or_else(|| absent(f.into()))?.uses() {
            pay(self.budget, self.cx.stop)?;
            let edge = u.edge();
            if !seen.insert(edge.id()) {
                continue;
            }
            let fins = fins(&edge, self.budget, self.cx.stop)?;
            read.points
                .extend([edge.start().point(), edge.end().point()]);
            read.points.extend(edge.middle());
            read.sides.push(Side { edge, fins });
        }
        let read = Rc::new(read);
        self.outlines.insert(f, Rc::clone(&read));
        Ok(read)
    }

    /// Whether face `r`, beside the plane through `at` with the outer normal `n`, goes farthest from it on
    /// that side, read at the ends and middles of its edges: a round tangent to the plane is all on
    /// one side of it.
    fn above(&mut self, r: FaceId, at: Point3, n: Vec3) -> Result<bool, LocalError> {
        let outline = self.outline(r)?;
        let mut far = 0.0_f64;
        for &p in &outline.points {
            pay(self.budget, self.cx.stop)?;
            let h = (p - at).dot(n);
            if h.abs() > far.abs() {
                far = h;
            }
        }
        Ok(far > self.body.resolution().zone().mm())
    }

    /// How the two faces across `e` meet.
    fn joint(&mut self, e: EdgeId) -> Result<Joint, LocalError> {
        if let Some(&told) = self.joints.get(&e) {
            return Ok(told);
        }
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let across = fins(&edge, self.budget, self.cx.stop)?;
        let stop = self.cx.stop;
        let net = |&f: &FaceId| matches!(kind(self.body, f), Some(Surface::Nurbs(_)));
        let nets = across.iter().any(net);
        let read = if nets {
            tangent_all_along(self.body, e, NET_ANGLE, self.budget, stop)
        } else {
            tangent_as_stored(self.body, e, TANGENT_ANGLE, self.budget, stop)
        };
        let told = match read {
            Ok(Tangency::NotTangent { .. }) | Err(BodyqError::Refused(_)) => Joint::Sharp,
            Ok(Tangency::Tangent { .. }) if !nets => Joint::Smooth,
            Ok(Tangency::Undecided { .. }) if self.at_a_pole(&edge, &across)? => Joint::Smooth,
            Ok(_) | Err(BodyqError::Unsupported(_)) => Joint::Open,
            Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
            Err(BodyqError::Exhausted { limit }) => {
                return Err(CurveError::Exhausted(Exhausted { limit }).into());
            }
            Err(other) => return Err(LocalDefect::Tangency(other).into()),
        };
        self.joints.insert(e, told);
        Ok(told)
    }

    /// Whether `e` ends at the pole of a horn torus and is shown to be tangent all the same. There the surface
    /// alone has no normal, but the face has one along this edge: its limit on the meridian the edge
    /// runs down, which the face's own use of it names. Nothing else is told here: an edge that ends at no
    /// pole is as open as it was read.
    ///
    /// Each face's normal along the edge is compared with the direction from the circle's centre
    /// ([`off_ball`]), and the two together are held to [`TANGENT_ANGLE`]. The rounding of the stored
    /// places is allowed on top, both faces' together, up to as much again.
    fn at_a_pole(&mut self, e: &Edge<'_>, across: &[FaceId]) -> Result<bool, LocalError> {
        let (
            &[a, b],
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            },
        ) = (across, e.shape())
        else {
            return Ok(false);
        };
        let zone = self.body.resolution().zone().mm();
        let ends = [e.start().point(), e.end().point()];
        let pole = |s: &Surface| match s {
            Surface::Torus(t) => {
                (t.pole()).is_some_and(|p| ends.iter().any(|&end| (end - p.point).length() <= zone))
            }
            _ => false,
        };
        if !(pole(self.surface(a)?) || pole(self.surface(b)?)) {
            return Ok(false);
        }
        let mut read = Vec::with_capacity(2);
        for f in [a, b] {
            let s = self.surface(f)?;
            let along = if matches!(s, Surface::Torus(_)) {
                self.meridian(f, e.id())?
            } else {
                None
            };
            let Some(out) = out_side(self.body, f)? else {
                return Ok(false);
            };
            read.extend(off_ball(s, c, along).map(|off| (out, off)));
        }
        let [(x, p), (y, q)] = &read[..] else {
            return Ok(false);
        };
        Ok(x * p.sign == y * q.sign && one_normal(p, q))
    }

    /// Where face `f`'s use of `e` begins and ends across the meridians, by its image: `None` where that is
    /// no line down one of them.
    fn meridian(&mut self, f: FaceId, e: EdgeId) -> Result<Option<[f64; 2]>, LocalError> {
        for u in self.body.face(f).ok_or_else(|| absent(f.into()))?.uses() {
            pay(self.budget, self.cx.stop)?;
            if u.edge().id() != e {
                continue;
            }
            return Ok(match u.geom() {
                UseGeom::Pcurve {
                    curve: curve @ (Curve2::Line(_) | Curve2::AngleLine(_)),
                    interval,
                } => {
                    let [from, to] = [interval.min(), interval.max()].map(|t| curve.point(t).x);
                    ((to - from).abs() < 0.25).then_some([from, to])
                }
                _ => None,
            });
        }
        Ok(None)
    }

    /// Which rounds of `rims`, each a moved flat and a round on an outside edge beside it, go with their flats:
    /// all beside one patch of moved faces where one of them is curved along its edge ([`rolls_along`]), and no
    /// others. A patch is what hangs together by an edge between two moved faces, by a round beside both, or by
    /// an edge between two such rounds: a top elsewhere on the body, moved in the same call, has no say.
    ///
    /// perf: where one of them is curved, a unit for each edge of a moved face and of a round and each fin there.
    fn following(
        &mut self,
        moved: &BTreeSet<FaceId>,
        rims: &[(FaceId, FaceId)],
    ) -> Result<BTreeSet<FaceId>, LocalError> {
        let mut rolling = Vec::new();
        for &(_, r) in rims {
            pay(self.budget, self.cx.stop)?;
            if rolls_along(self.surface(r)?) {
                rolling.push(r);
            }
        }
        let mut go = BTreeSet::new();
        if rolling.is_empty() {
            return Ok(go);
        }
        let mut patch = Sets::default();
        for &(m, r) in rims {
            pay(self.budget, self.cx.stop)?;
            patch.join(m, r);
        }
        let rounds: BTreeSet<FaceId> = rims.iter().map(|x| x.1).collect();
        for all in [moved, &rounds] {
            for &f in all {
                let outline = self.outline(f)?;
                for side in &outline.sides {
                    pay(self.budget, self.cx.stop)?;
                    for &g in &side.fins {
                        pay(self.budget, self.cx.stop)?;
                        if g != f && all.contains(&g) {
                            patch.join(f, g);
                        }
                    }
                }
            }
        }
        let rolling: BTreeSet<FaceId> = rolling.into_iter().map(|r| patch.root(r)).collect();
        for &r in &rounds {
            pay(self.budget, self.cx.stop)?;
            if rolling.contains(&patch.root(r)) {
                go.insert(r);
            }
        }
        Ok(go)
    }

    /// Whether one of `rails`, the edges between round `r` and a moved plane, runs along the round and is
    /// tangent: `Some(true)` where that is shown, `Some(false)` where it is open.
    fn rail(&mut self, r: FaceId, rails: &BTreeSet<EdgeId>) -> Result<Option<bool>, LocalError> {
        let zone = self.body.resolution().zone().mm();
        let on = self.surface(r)?;
        let mut open = None;
        for &e in rails {
            pay(self.budget, self.cx.stop)?;
            let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
            if !along(on, &edge, zone) {
                continue;
            }
            match self.joint(e)? {
                Joint::Smooth => return Ok(Some(true)),
                Joint::Open => open = Some(false),
                Joint::Sharp => {}
            }
        }
        Ok(open)
    }

    /// What round `r` rests on across from its rail on the moved plane `m`, normal `n`: every face
    /// that is shown to be tangent along it, or where none is, whether one is not told. `None` where
    /// there is none, or none that makes a corner with `m`.
    fn walls(
        &mut self,
        r: FaceId,
        m: FaceId,
        n: Vec3,
        moved: &BTreeSet<FaceId>,
    ) -> Result<Option<Across<'a>>, LocalError> {
        let zone = self.body.resolution().zone().mm();
        let on = self.surface(r)?;
        let outline = self.outline(r)?;
        let mut across = Across::default();
        let mut open = false;
        for side in &outline.sides {
            pay(self.budget, self.cx.stop)?;
            let [a, b] = side.fins[..] else { continue };
            let s = if a == r { b } else { a };
            if s == r || s == m || !along(on, &side.edge, zone) {
                continue;
            }
            let wall = self.surface(s)?;
            // One that runs on from the moved face makes no corner with it.
            let corner = match wall {
                _ if matches!(on, Surface::Nurbs(_)) => true,
                Surface::Plane(p) => p.frame().z().as_vec().cross(n).length() > APART,
                Surface::Cylinder(c) => c.frame().z().as_vec().dot(n).abs() > APART,
                _ => true,
            };
            match self.joint(side.edge.id())? {
                Joint::Sharp => continue,
                Joint::Open => {
                    open = open || corner;
                    continue;
                }
                Joint::Smooth => {}
            }
            across.shown = across.shown || corner;
            if moved.contains(&s) {
                continue;
            }
            across.stay.push(s);
            across.all.push(wall);
            match wall {
                Surface::Plane(_) | Surface::Cylinder(_) if corner => across.slid.push(wall),
                _ => across.rolled = across.rolled || corner,
            }
        }
        Ok((across.shown || open).then_some(across))
    }

    /// The rounds `rings` rolled on along their walls, where each is about one axis with its plane and its walls
    /// and runs into nothing that is tangent to it. `None` where one is not.
    fn rolled(
        &mut self,
        moved: &BTreeSet<FaceId>,
        rings: &BTreeMap<FaceId, Vec<Ring<'a>>>,
        resting: &BTreeSet<FaceId>,
        t: Vec3,
    ) -> Result<Option<Slid>, LocalError> {
        let zone = self.body.resolution().zone().mm();
        for &m in moved {
            pay(self.budget, self.cx.stop)?;
            if !matches!(self.surface(m)?, Surface::Plane(_)) {
                return Ok(None);
            }
        }
        let mut still = resting.clone();
        let mut onto = Vec::with_capacity(rings.len());
        for (&r, beside) in rings {
            pay(self.budget, self.cx.stop)?;
            // Between two moved planes it has two places.
            let ([ring], Surface::Torus(on)) = (&beside[..], self.surface(r)?) else {
                return Ok(None);
            };
            let [wall] = ring.walls[..] else {
                return Ok(None);
            };
            if !ring.shown {
                return Ok(None);
            }
            let Some(to) = rolled_on(on, ring.plane, wall, t, zone) else {
                return Ok(None);
            };
            let outline = self.outline(r)?;
            for side in &outline.sides {
                for &g in &side.fins {
                    pay(self.budget, self.cx.stop)?;
                    if g == r || moved.contains(&g) || resting.contains(&g) {
                        continue;
                    }
                    if rings.contains_key(&g) || self.joint(side.edge.id())? != Joint::Sharp {
                        return Ok(None);
                    }
                    still.insert(g);
                }
            }
            onto.push((r, Surface::Torus(to)));
        }
        Ok(Some(Slid {
            still,
            by: Goes::Onto(onto),
        }))
    }

    /// Whether `r` lies on the tube of one of `rounds` that is none of `alone`.
    fn goes_on(
        &mut self,
        r: FaceId,
        rounds: &BTreeSet<FaceId>,
        alone: &BTreeSet<FaceId>,
    ) -> Result<bool, LocalError> {
        let Some(over) = self.body.bounding_box() else {
            return Ok(false);
        };
        for &g in rounds {
            pay(self.budget, self.cx.stop)?;
            let res = self.body.resolution();
            if !alone.contains(&g) && same_surface(self.surface(r)?, self.surface(g)?, &over, res) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Adds to `rounds`, moved by `by`, what they run into. Gives the faces beside them, across an edge or
    /// at a corner, that it leaves in place; `None` where a round runs into one that can't go along,
    /// or that is not shown to belong to it or not, or where one of `resting`, the walls the rounds
    /// first found rest on, would not stay.
    fn taken(
        &mut self,
        moved: &BTreeSet<FaceId>,
        rounds: &mut BTreeSet<FaceId>,
        resting: &BTreeSet<FaceId>,
        by: Vec3,
    ) -> Result<Option<BTreeSet<FaceId>>, LocalError> {
        let zone = self.body.resolution().zone().mm();
        // perf: read off the stored numbers, whatever the surface: a face met only at a corner costs the
        // same as any, however large its net.
        let stays = |s: &Surface| leaves(s, by) <= zone;
        // A wall that is a round of the same faces too would have to stay and go.
        for &g in resting.intersection(rounds) {
            pay(self.budget, self.cx.stop)?;
            if !stays(self.surface(g)?) {
                return Ok(None);
            }
        }
        let mut still = BTreeSet::new();
        // The faces the translation would take off their own surfaces.
        let mut off = BTreeSet::new();
        let mut next: Vec<FaceId> = rounds.iter().copied().collect();
        while let Some(r) = next.pop() {
            let outline = self.outline(r)?;
            for side in &outline.sides {
                for &g in &side.fins {
                    pay(self.budget, self.cx.stop)?;
                    if moved.contains(&g) || rounds.contains(&g) || still.contains(&g) {
                        continue;
                    }
                    let s = self.surface(g)?;
                    if !off.contains(&g) {
                        if stays(s) {
                            still.insert(g);
                            continue;
                        }
                        if resting.contains(&g) {
                            return Ok(None);
                        }
                        off.insert(g);
                    }
                    match self.joint(side.edge.id())? {
                        Joint::Sharp => {}
                        Joint::Smooth if s.is_analytic() && !matches!(s, Surface::Plane(_)) => {
                            rounds.insert(g);
                            next.push(g);
                        }
                        Joint::Smooth | Joint::Open => return Ok(None),
                    }
                }
            }
        }
        let mut corners = BTreeSet::new();
        for &r in rounds.iter() {
            let outline = self.outline(r)?;
            for v in outline.sides.iter().flat_map(|s| s.edge.ends()) {
                pay(self.budget, self.cx.stop)?;
                if !corners.insert(v) {
                    continue;
                }
                let vertex = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
                for e in vertex.edges() {
                    pay(self.budget, self.cx.stop)?;
                    for g in fins(&e, self.budget, self.cx.stop)? {
                        if moved.contains(&g)
                            || rounds.contains(&g)
                            || still.contains(&g)
                            || off.contains(&g)
                        {
                            continue;
                        }
                        if stays(self.surface(g)?) {
                            still.insert(g);
                        } else {
                            off.insert(g);
                        }
                    }
                }
            }
        }
        Ok(Some(still))
    }
}

/// `on`, a tube tangent to the plane `p` and to `wall`, rolled on to where `p` is moved by `t`: its centre circle
/// keeps its distance from the wall, so it goes along the wall's own ruling as far as the plane rises. `None`
/// where the three are not about one axis, or the tube would reach the axis.
fn rolled_on(on: &Torus, p: &Plane, wall: &Surface, t: Vec3, zone: f64) -> Option<Torus> {
    let (o, z) = (on.frame().origin(), on.frame().z().as_vec());
    let size = on.major().mm() + on.minor().mm();
    let (w, slope) = match wall {
        Surface::Cylinder(c) => (c.frame(), 0.0),
        Surface::Cone(c) => (c.frame(), c.slope_along_z()),
        _ => return None,
    };
    let (q, a) = (w.origin(), w.z().as_vec());
    let n = p.frame().z().as_vec();
    let apart = (o - q).cross(a).length();
    if apart > zone || z.cross(a).length() * size > zone || z.cross(n).length() * size > zone {
        return None;
    }
    // (the plane is square to the axis: as far along the one as along the other)
    let up = goes(n, t).mid() * n.dot(z).signum();
    let major = on.major().mm() + slope * a.dot(z).signum() * up;
    if major - on.minor().mm() <= zone {
        return None;
    }
    let f = on.frame();
    let frame = Frame::from_axes(o + z * up, f.x().as_vec(), z).ok()?;
    Torus::new(frame, Length::from_mm(major), on.minor(), on.sense()).ok()
}

/// Whether `e` runs along the round `on`. A net that is no plane, cylinder, cone or ball: any of its
/// smooth edges may be its rail.
fn along(on: &Surface, e: &Edge<'_>, zone: f64) -> bool {
    match (on, e.shape()) {
        (Surface::Nurbs(_), _) => true,
        (on, EdgeShape::Curve { curve, .. }) => is_rail(on, curve, zone),
        _ => false,
    }
}

/// How a surface's own normal along a circle stands to the direction from the circle's centre.
struct OffBall {
    /// The same way, or the other.
    sign: f64,
    /// The most the two are apart, radians.
    angle: f64,
    /// What of that the rounding of the stored places can be.
    rounding: f64,
}

/// Whether two faces that are `a` and `b` off the ball of one circle have one normal along it: their
/// angles together within [`TANGENT_ANGLE`] and what the rounding of the two can be. Where that rounding is
/// more than [`TANGENT_ANGLE`] itself, a crease could hide in it, and it is not told.
fn one_normal(a: &OffBall, b: &OffBall) -> bool {
    let rounding = a.rounding + b.rounding;
    rounding <= TANGENT_ANGLE && a.angle + b.angle <= TANGENT_ANGLE + rounding
}

/// [`OffBall`] of `s` along `c`, a circle of the ball that `s` is rolled by: a great circle of a ball,
/// a cross-section of a cylinder, the tube's circle of a torus on the meridians `on` (where the face's image
/// of it begins and ends). `None` for any other surface.
///
/// The normal is the direction from the ball's centre there. So a centre `d` off turns it by `d` over the
/// radius, and a circle's plane that leans off the cross-section by as much as it leans. A radius that differs
/// turns nothing but is counted too: the circle is then not on the surface.
fn off_ball(s: &Surface, c: &Circle, on: Option<[f64; 2]>) -> Option<OffBall> {
    let (at, z) = (c.frame().origin(), c.frame().z().as_vec());
    let r = c.radius().mm();
    let size = |p: Point3| p.x.abs().max(p.y.abs()).max(p.z.abs());
    let (centre, radius, off, lean, sense) = match s {
        Surface::Sphere(b) => {
            let o = b.frame().origin();
            (o, b.radius().mm(), (at - o).length(), 0.0, b.sense())
        }
        Surface::Cylinder(b) => {
            let (o, d) = (b.frame().origin(), b.frame().z().as_vec());
            let off = (at - o).cross(d).length();
            (o, b.radius().mm(), off, d.cross(z).length(), b.sense())
        }
        Surface::Torus(b) => {
            let (o, axis, major) = (b.frame().origin(), b.frame().z().as_vec(), b.major().mm());
            // The way out from the axis at each end of the use, its normal on the outer equator.
            let ways = on?.map(|u| b.normal(Point2::new(u, 0.0)).as_vec() * b.sense().sign());
            let [way, end] = ways;
            let apart = (way - end).length();
            let off = (at - (o + way * major)).length() + apart * major;
            let lean = z.cross(way.cross(axis)).length() + apart;
            (o, b.minor().mm(), off, lean, b.sense())
        }
        _ => return None,
    };
    Some(OffBall {
        sign: sense.sign(),
        angle: (off + (radius - r).abs()) / r + lean,
        rounding: rounding_of_copies(size(at).max(size(centre)).max(r)).mm() / r,
    })
}

#[cfg(test)]
mod tests;
