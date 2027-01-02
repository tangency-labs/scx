// Written for solidcorex. Apache-2.0.
//! The patch two rounds make where they turn a corner of the face they both roll on (row PF12378):
//! a slot right through a block, its floor and its walls rounded against the block's end. The
//! edge where floor and wall meet stands on that end and stays sharp, so the two rounds run to its
//! last point and a patch turns about it between them, from that point to an arc on the end.
//!
//! The patch is no round: it has one support, the face both rounds roll on, and no edge of its own.
//! It comes off with the two and the blend of their edges makes it again, as a corner's ball. Its
//! offset by itself is no patch of the moved rounds: the point it closes in would open.
//!
//! **Only what is made again is taken off.** The new patch is the turn of a quarter circle about the
//! sharp edge, so nothing else may stand in its place: a patch of another shape with the same edges
//! and the same tangent planes there would be lost without a word. [`read`] therefore takes the exact
//! turn alone, on planes, with every part of it checked, and leaves any other patch where it stands.
//!
//! The pin takes the rounds off and puts them back the same way
//! (`offset::offset_faces::OffsetFacesExecutive::collect` and `reblend`).

use core::f64::consts::FRAC_1_SQRT_2;
use std::collections::{BTreeMap, BTreeSet};

use scx_blend::Size as AskSize;
use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_local::blend::Recognised;
use scx_num::budget::Budget;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

use super::{Carried, Route, identified};
use crate::error::OffsetError;

/// A turn's patch and the two rounds it lies between.
#[derive(Debug, Clone, Copy)]
pub(super) struct Turn {
    pub(super) face: FaceId,
    pub(super) rounds: [FaceId; 2],
}

impl Turn {
    /// The patch as it goes with its rounds, of `size`: not made again itself.
    pub(super) fn carried(self, size: AskSize) -> Carried {
        Carried {
            face: self.face,
            supports: [self.face, self.face],
            size,
            section: Section::Circle,
            route: Route::Exact(None),
            linked: true,
            picked: false,
            stretches: None,
        }
    }
}

/// A unit for the next use, fin or edge of a walk, and a poll of the stop, before it is read.
///
/// # Errors
///
/// A stop or a spent budget.
pub(super) fn pay(balance: &mut Budget, cx: &mut Cx<'_>) -> Result<(), OffsetError> {
    pay_for(1, balance, cx)
}

/// [`pay`] for the next `n` units.
fn pay_for(n: u64, balance: &mut Budget, cx: &mut Cx<'_>) -> Result<(), OffsetError> {
    cx.stop.check().map_err(|_| OffsetError::Stopped)?;
    balance.charge(n).map_err(|_| OffsetError::Exhausted)?;
    cx.scratch.note_charged(n);
    Ok(())
}

/// Whether the edges at the body's vertices have been read. The first [`scx_brep::Vertex::edges`] of a body
/// finds them for all its vertices, so that is paid whole before it, once for all the patches read.
#[derive(Debug, Default)]
pub(super) struct Stars(bool);

impl Stars {
    /// Reads them unless they are read: `pay` is told a unit for each slot of the body's tables, a block
    /// at a time, before any is found.
    ///
    /// # Errors
    ///
    /// Those of `pay`; nothing is found then.
    pub(super) fn read(
        &mut self,
        body: &Brep,
        pay: impl FnMut(usize) -> Result<(), OffsetError>,
    ) -> Result<(), OffsetError> {
        if !self.0 {
            body.read_stars_by(pay)?;
            self.0 = true;
        }
        Ok(())
    }
}

/// An edge of the patch: the face across it, its ends and its circle's place.
struct Side {
    across: FaceId,
    ends: [VertexId; 2],
    points: [Point3; 2],
    centre: Point3,
    normal: Vec3,
    radius: f64,
    middle: Point3,
}

/// The patch by itself: its pole, axis, radius and the length two places may be apart and be one.
struct Horn {
    pole: Point3,
    axis: Vec3,
    r: f64,
    tol: f64,
}

/// The face `f` as a turn's patch (module docs), `None` for any other face. Checked, each within the
/// section tolerance:
/// - the patch lies on a horn torus, whose pole is its one collapsed point, with three edges;
/// - the face `E` both rounds roll on is a plane square to the axis, the radius off the pole; the
///   edge there is the circle of the radius about the axis;
/// - each other edge is a quarter of the tube's circle, from the pole to that edge;
/// - the face across it is a cylinder of the same radius about that circle's axis, with a ruling on
///   `E` and one from the pole on a plane it touches there, which so holds the axis;
/// - those two planes meet in an edge that ends in the pole, and the patch turns the short way
///   between them.
///
/// The surface and the three edges are then all of the patch (its box tells the small side of them), so it has no shape of its own left. Just one of
/// the three edges may be the one on `E`.
///
/// # Errors
///
/// A stop or a spent budget: a unit for each use, fin and edge read, the parts of the patch's box
/// ([`scx_brep::Face::uv_box_by`]), and what `stars` has still to read.
pub(super) fn read(
    body: &Brep,
    f: FaceId,
    stars: &mut Stars,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Turn>, OffsetError> {
    pay(balance, cx)?;
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let Surface::Torus(torus) = face.surface() else {
        return Ok(None);
    };
    let Some(pole) = torus.pole() else {
        return Ok(None);
    };
    if face.loops().len() != 1 {
        return Ok(None);
    }
    let horn = Horn {
        pole: pole.point,
        axis: torus.frame().z().as_vec(),
        r: torus.minor().mm(),
        tol: body.resolution().xsect().mm(),
    };
    let mut sides: Vec<Side> = Vec::with_capacity(3);
    for u in face.uses() {
        pay(balance, cx)?;
        let edge = u.edge();
        if matches!(edge.shape(), EdgeShape::Collapsed) {
            if edge.start().point().distance(horn.pole) > horn.tol {
                return Ok(None);
            }
            continue;
        }
        if sides.len() == 3 {
            return Ok(None);
        }
        let Some(side) = side(f, edge) else {
            return Ok(None);
        };
        sides.push(side);
    }
    let [a, b, c] = &sides[..] else {
        return Ok(None);
    };
    // the small side of the three edges, not the rest of the torus
    let uv = face.uv_box_by(|parts| pay_for(parts, balance, cx))?;
    if !uv.is_some_and(|b| b.max().y - b.min().y < 0.5) {
        return Ok(None);
    }
    let mut found = None;
    for [on, p, q] in [[a, b, c], [b, c, a], [c, a, b]] {
        if !horn.turns(body, on, [p, q])
            || !supported((body, stars), &horn, f, on, [p, q], balance, cx)?
        {
            continue;
        }
        let turn = Turn {
            face: f,
            rounds: [p.across, q.across],
        };
        if found.replace(turn).is_some() {
            return Ok(None);
        }
    }
    Ok(found)
}

/// An edge of `f` on a circle, between `f` and one other face; `None` for any other.
fn side(f: FaceId, edge: Edge<'_>) -> Option<Side> {
    let EdgeShape::Curve {
        curve: Curve::Circle(c),
        interval,
    } = edge.shape()
    else {
        return None;
    };
    if edge.fins().len() != 2 {
        return None;
    }
    Some(Side {
        across: edge.fins().map(|n| n.face).find(|&g| g != f)?,
        ends: edge.ends(),
        points: [edge.start().point(), edge.end().point()],
        centre: c.frame().origin(),
        normal: c.frame().z().as_vec(),
        radius: c.radius().mm(),
        middle: c.point(interval.mid()),
    })
}

impl Horn {
    fn at(&self, a: Point3, b: Point3) -> bool {
        a.distance(b) <= self.tol
    }

    /// Whether two unit vectors are one line's within the tolerance over the radius.
    fn along(&self, a: Vec3, b: Vec3) -> bool {
        a.cross(b).length() * self.r <= self.tol
    }

    fn square(&self, a: Vec3, b: Vec3) -> bool {
        a.dot(b).abs() * self.r <= self.tol
    }

    fn sized(&self, r: f64) -> bool {
        (r - self.r).abs() <= self.tol
    }

    /// The way from the pole along the axis to `plane`, on the side of `centre`, the middle of the edge
    /// there. The plane is read at the place that edge must turn about: a plane tilted within the tolerance
    /// is as far off at its own origin as that lies away.
    fn up(&self, plane: &Plane, centre: Point3) -> Option<Vec3> {
        let up = self.axis * (centre - self.pole).dot(self.axis).signum();
        let normal = plane.frame().z().as_vec();
        let off = (self.pole + up * self.r - plane.frame().origin()).dot(normal);
        (self.along(normal, self.axis) && off.abs() <= self.tol).then_some(up)
    }

    /// The way from the pole to the middle of the tube at the round's edge `p`.
    fn out(&self, p: &Side) -> Vec3 {
        (p.centre - self.pole) / self.r
    }

    /// The patch's own part of [`read`]: the plane, the three edges, and the rounds' cylinders.
    fn turns(&self, body: &Brep, on: &Side, rounds: [&Side; 2]) -> bool {
        let Some(Surface::Plane(end)) = body.face(on.across).map(scx_brep::Face::surface) else {
            return false;
        };
        let Some(up) = self.up(end, on.centre) else {
            return false;
        };
        let far = self.pole + up * self.r;
        if !self.at(on.centre, far) || !self.sized(on.radius) || !self.along(on.normal, up) {
            return false;
        }
        for p in rounds {
            let out = self.out(p);
            // the tube's circle, a quarter of it, from the pole to the end of `on`
            let quarter = p.centre + (up - out) * (FRAC_1_SQRT_2 * self.r);
            let Some(end) =
                (0..2).find(|&i| p.points.get(i).is_some_and(|x| self.at(*x, self.pole)))
            else {
                return false;
            };
            let (Some(top), Some(v)) = (p.points.get(1 - end), p.ends.get(1 - end)) else {
                return false;
            };
            if !self.sized(p.radius)
                || !self.sized((p.centre - self.pole).length())
                || !self.square(out, up)
                || !self.square(p.normal, up)
                || !self.square(p.normal, out)
                || !self.at(p.middle, quarter)
                || !self.at(*top, p.centre + up * self.r)
                || !on.ends.contains(v)
            {
                return false;
            }
            let Some(Surface::Cylinder(c)) = body.face(p.across).map(scx_brep::Face::surface)
            else {
                return false;
            };
            let axis = c.frame().z().as_vec();
            if !self.sized(c.radius().mm())
                || !self.along(axis, p.normal)
                || (p.centre - c.frame().origin()).cross(axis).length() > self.tol
            {
                return false;
            }
        }
        // The short way between the two, at an angle that has one.
        let [p, q] = rounds;
        let (a, b) = (self.out(p), self.out(q));
        let between = a + b;
        p.across != q.across
            && a.cross(b).length() * self.r > self.tol
            && self.at(on.middle, far + between * (self.r / between.length()))
    }

    /// Whether `edge` is a straight ruling from the end `v` along `way`.
    fn ruling(&self, edge: Edge<'_>, v: VertexId, way: Vec3) -> bool {
        edge.ends().contains(&v)
            && matches!(
                edge.shape(),
                EdgeShape::Curve { curve: Curve::Line(l), .. }
                    if l.direction().normalized().is_some_and(|d| self.along(d.as_vec(), way))
            )
    }
}

/// The supports' part of [`read`]: each round's ruling on `on`'s face and on a wall of its own, a
/// plane through the axis, and the two walls' edge that ends in the pole.
///
/// # Errors
///
/// A stop or a spent budget.
fn supported(
    (body, stars): (&Brep, &mut Stars),
    horn: &Horn,
    f: FaceId,
    on: &Side,
    rounds: [&Side; 2],
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let mut walls: Vec<FaceId> = Vec::with_capacity(2);
    let mut poles: BTreeSet<VertexId> = BTreeSet::new();
    for p in rounds {
        let Some(round) = body.face(p.across) else {
            return Ok(false);
        };
        let [a, b] = p.ends;
        let pole = if on.ends.contains(&a) { b } else { a };
        let top = if pole == a { b } else { a };
        poles.insert(pole);
        let (mut rolls, mut wall) = (false, None);
        for u in round.uses() {
            pay(balance, cx)?;
            let edge = u.edge();
            if edge.fins().len() != 2 {
                continue;
            }
            let Some(g) = edge.fins().map(|n| n.face).find(|&g| g != p.across) else {
                continue;
            };
            rolls |= g == on.across && horn.ruling(edge, top, p.normal);
            if g != f && horn.ruling(edge, pole, p.normal) && wall.replace(g).is_some() {
                return Ok(false);
            }
        }
        let Some(g) = wall.filter(|_| rolls) else {
            return Ok(false);
        };
        let Some(Surface::Plane(plane)) = body.face(g).map(scx_brep::Face::surface) else {
            return Ok(false);
        };
        let n = plane.frame().z().as_vec();
        if !horn.along(n, horn.out(p))
            || (plane.frame().origin() - horn.pole).dot(n).abs() > horn.tol
        {
            return Ok(false);
        }
        walls.push(g);
    }
    let ([a, b], Some(&pole), 1) = (&walls[..], poles.first(), poles.len()) else {
        return Ok(false);
    };
    if a == b {
        return Ok(false);
    }
    stars.read(body, |slots| pay_for(slots as u64, balance, cx))?;
    let mut sharp = 0;
    for edge in body
        .vertex(pole)
        .into_iter()
        .flat_map(scx_brep::Vertex::edges)
    {
        pay(balance, cx)?;
        let between = edge.fins().len() == 2 && edge.fins().all(|n| n.face == *a || n.face == *b);
        sharp += usize::from(between && horn.ruling(edge, pole, horn.axis));
    }
    Ok(sharp == 1)
}

/// What [`reached`] has read, kept from one ask to the next.
#[derive(Debug, Default)]
pub(super) struct Reach {
    /// The edges at the vertices, for the patches of a body offset whole too.
    pub(super) stars: Stars,
    /// The turns, by their patch.
    pub(super) turns: BTreeMap<FaceId, Turn>,
    /// The faces read as one, a turn or not.
    read: BTreeSet<FaceId>,
    /// How many of the carried rounds are read.
    done: usize,
}

/// The turns the rounds of `carried` end on, put in `reach`, and the rounds across them not carried yet
/// (`has` holds those that are), each with its chain. Neither the patch nor a round across is asked
/// itself. Each carried round is read once, and each face beside them once.
///
/// # Errors
///
/// A stop or a spent budget.
pub(super) fn reached(
    body: &Brep,
    asked: &BTreeMap<FaceId, Length>,
    (carried, has): (&[Carried], &BTreeSet<FaceId>),
    reach: &mut Reach,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let mut more = BTreeSet::new();
    let from = core::mem::replace(&mut reach.done, carried.len());
    for c in carried.iter().skip(from) {
        pay(balance, cx)?;
        if !matches!(c.size, AskSize::Radius(_)) || matches!(c.route, Route::Moved(_)) {
            continue;
        }
        let Some(face) = body.face(c.face) else {
            continue;
        };
        for g in face.uses().flat_map(|u| u.edge().fins().map(|n| n.face)) {
            pay(balance, cx)?;
            if g == c.face
                || c.supports.contains(&g)
                || has.contains(&g)
                || asked.contains_key(&g)
                || !reach.read.insert(g)
            {
                continue;
            }
            let Some(turn) = read(body, g, &mut reach.stars, balance, cx)? else {
                continue;
            };
            reach.turns.insert(g, turn);
            for r in turn.rounds {
                if has.contains(&r) || !more.insert(r) {
                    continue;
                }
                let read = cx.metered(&mut *balance, |cx| identified(body, r, cx))?;
                if let Recognised::Found(chain) = read {
                    for f in chain.faces() {
                        pay(balance, cx)?;
                        if !has.contains(f) {
                            more.insert(*f);
                        }
                    }
                }
            }
        }
    }
    Ok(more)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_blend::{BlendAsk, blend};
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{NoTrace, Proofs, Scratch, Settings};
    use scx_brep::{Document, EdgeId};
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;

    use super::*;
    use crate::read_nets::OwnSurfaces;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn with_cx<T>(stop: &Stop, run: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let (doc, mut scratch) = (Document::default(), Scratch::new());
        let settings = Settings::new().with_proofs(Proofs::Sample);
        run(&mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace))
    }

    fn block(low: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
        let at = Frame::new(Point3::new(low[0], low[1], low[2]), Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&at, size.map(mm), cx).unwrap().body
    }

    /// A block with `n` slots right through, 4 wide and 4 deep, every edge of theirs with it rounded by 0.5:
    /// four turns a slot.
    fn slots(n: u32, cx: &mut Cx<'_>) -> Brep {
        let mut b = block([0., 0., 0.], [8. * f64::from(n), 10., 8.], cx);
        for i in 0..n {
            let tool = block([8. * f64::from(i) + 2., -1., 4.], [4., 12., 9.], cx);
            b = boolean(&b, &tool, BooleanOp::Subtract, cx).unwrap().body;
        }
        let inside = |s: &Surface| {
            let Surface::Plane(p) = s else { return false };
            let (z, o) = (p.frame().z().as_vec(), p.frame().origin());
            (z.z.abs() > 0.9 && (o.z - 4.).abs() < 1e-9)
                || (z.x.abs() > 0.9 && o.x > 1. && o.x < 8. * f64::from(n) - 1.)
        };
        let slot: BTreeSet<FaceId> = b
            .faces()
            .filter(|f| inside(f.surface()))
            .map(scx_brep::Face::id)
            .collect();
        let edges: Vec<EdgeId> = b
            .edges()
            .filter(|e| e.fins().filter(|f| slot.contains(&f.face)).count() == 1)
            .map(Edge::id)
            .collect();
        let ask = BlendAsk {
            edges,
            size: AskSize::Radius(mm(0.5)),
            section: Section::Circle,
        };
        blend(&b, &[ask], cx).unwrap().done.body
    }

    fn tori(b: &Brep) -> Vec<FaceId> {
        b.faces()
            .filter(|f| matches!(f.surface(), Surface::Torus(_)))
            .map(scx_brep::Face::id)
            .collect()
    }

    /// [`read`] with nothing of the body read before.
    fn alone(
        b: &Brep,
        f: FaceId,
        m: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Turn>, OffsetError> {
        read(b, f, &mut Stars::default(), m, cx)
    }

    /// [`read`] with the edges at the vertices read before.
    fn after(
        b: &Brep,
        f: FaceId,
        m: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Turn>, OffsetError> {
        read(b, f, &mut Stars(true), m, cx)
    }

    /// `ask` on `limit`, and what it charged.
    fn on<T>(
        limit: u64,
        stopped: bool,
        ask: impl FnOnce(&mut Budget, &mut Cx<'_>) -> Result<T, OffsetError>,
    ) -> (Result<T, OffsetError>, u64) {
        let (stop, mut budget) = (Stop::new(), Budget::new(limit));
        if stopped {
            stop.set();
        }
        let made = with_cx(&stop, |cx| ask(&mut budget, cx));
        (made, budget.used())
    }

    /// `ask` ends well on exactly what it charges, is exhausted on every grant short of it, and stops.
    fn metered<T>(ask: impl Fn(&mut Budget, &mut Cx<'_>) -> Result<T, OffsetError>) -> u64 {
        let used = on(u64::MAX, false, &ask);
        assert!(used.0.is_ok());
        let used = used.1;
        assert!(on(used, false, &ask).0.is_ok());
        for limit in (0..used).step_by(1 + used as usize / 40).chain([used - 1]) {
            let made = on(limit, false, &ask).0;
            assert!(
                matches!(made, Err(OffsetError::Exhausted)),
                "{limit} of {used}"
            );
        }
        let (made, spent) = on(u64::MAX, true, &ask);
        assert!(matches!(made, Err(OffsetError::Stopped)));
        assert_eq!(spent, 0);
        used
    }

    /// Every turn of a slot is read, and between just the two rounds it touches; the walk is paid to the
    /// unit.
    #[test]
    fn a_turn_is_read_on_a_grant() {
        let b = with_cx(&Stop::new(), |cx| slots(1, cx));
        let found = tori(&b);
        assert_eq!(found.len(), 4);
        for f in found {
            let turn = on(u64::MAX, false, |m, cx| alone(&b, f, m, cx)).0.unwrap();
            let turn = turn.unwrap();
            assert_eq!(turn.face, f);
            for r in turn.rounds {
                let round = b.face(r).unwrap();
                assert!(matches!(round.surface(), Surface::Cylinder(_)));
                assert!(round.uses().any(|u| u.edge().fins().any(|n| n.face == f)));
            }
            metered(|m, cx| alone(&b, f, m, cx));
        }
    }

    /// A body with 65,536 empty vertex slots, nothing of it read before. The edges at a vertex are found
    /// for the whole body at the first ask, so that is paid by the slot before it: a grant short of it ends
    /// there, and so does a stop set on the way. Further patches don't pay for it again.
    #[test]
    fn the_edges_at_the_vertices_are_paid_before_they_are_found() {
        const EMPTY: usize = 65_536;
        let cold = || {
            let b = with_cx(&Stop::new(), |cx| slots(1, cx));
            let mut draft = b.edit();
            let one = b.vertices().next().unwrap().record().clone();
            let made: Vec<_> = (0..EMPTY)
                .map(|_| draft.add_vertex(one.clone()).unwrap())
                .collect();
            for v in made {
                draft.remove_vertex(v).unwrap();
            }
            let doc = Document::default();
            draft.finish(&doc).map_err(|u| u.cause).unwrap().0
        };
        let b = cold();
        let found = tori(&b);
        let f = found[0];
        let walk = on(u64::MAX, false, |m, cx| after(&cold(), f, m, cx)).1;
        let setup = EMPTY as u64;
        for limit in [walk - 2, walk, walk + 1024, setup / 2, setup] {
            let b = cold();
            let (made, used) = on(limit, false, |m, cx| alone(&b, f, m, cx));
            assert!(
                matches!(made, Err(OffsetError::Exhausted)),
                "{limit}: {used}"
            );
        }
        // a stop on the way: no more is asked for, and the stars are not taken as read
        let (mut stars, mut blocks) = (Stars::default(), 0);
        let made = stars.read(&b, |_| {
            blocks += 1;
            if blocks > 3 {
                Err(OffsetError::Stopped)
            } else {
                Ok(())
            }
        });
        assert!(matches!(made, Err(OffsetError::Stopped)));
        assert_eq!((blocks, stars.0), (4, false));
        let (all, used) = on(u64::MAX, false, |m, cx| {
            let mut stars = Stars::default();
            let mut turns = 0;
            for &f in &found {
                turns += usize::from(read(&b, f, &mut stars, m, cx)?.is_some());
            }
            Ok(turns)
        });
        assert_eq!(all.unwrap(), 4);
        assert!(used > setup && used < setup + 1000, "{used}");
    }

    /// The end's plane is read where the turn is: tilted by a millionth, with its origin 1000 away, it
    /// still goes through the end of the turn. One that is off there by 1e-3 is not the end, though its
    /// origin is level with it.
    #[test]
    fn the_end_is_read_at_the_turn() {
        let horn = Horn {
            pole: Point3::ORIGIN,
            axis: Vec3::Z,
            r: 0.5,
            tol: 2e-5,
        };
        let tilt = 1e-6;
        let normal = Vec3::new(tilt, 0., 1.);
        for side in [1., -1.] {
            let centre = Point3::new(0., 0., 0.5 * side);
            let plane = |z: f64| {
                let at = Point3::new(1000., 0., z);
                Plane::new(Frame::new(at, normal, Vec3::Y).unwrap())
            };
            let through = plane(0.5 * side - 1000. * tilt);
            let up = horn.up(&through, centre).unwrap();
            assert!((up - Vec3::Z * side).length() < 1e-15);
            assert!(horn.up(&plane(0.5 * side), centre).is_none());
        }
    }

    /// Edges cut in many: a rail of a round in 200 pieces is still walked once, each piece paid; a patch whose
    /// own edge is cut has a fourth side and is no turn, told without reading the rest.
    #[test]
    fn a_long_divided_rail_is_walked_once() {
        let b = with_cx(&Stop::new(), |cx| slots(1, cx));
        let f = tori(&b)[0];
        let plain = on(u64::MAX, false, |m, cx| after(&b, f, m, cx));
        let turn = plain.0.unwrap().unwrap();
        // the round's first rail
        let rail = b
            .face(turn.rounds[0])
            .unwrap()
            .uses()
            .map(scx_brep::Use::edge);
        let rail = rail
            .filter(|e| {
                matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                )
            })
            .map(Edge::id)
            .next()
            .unwrap();
        let cut = |b: &Brep, e: EdgeId, n: u32| {
            let EdgeShape::Curve { interval, .. } = b.edge(e).unwrap().shape() else {
                panic!("no curve")
            };
            let (lo, hi) = (interval.min(), interval.max());
            let mut draft = b.edit();
            let mut last = e;
            for i in 1..n {
                let t = lo + (hi - lo) * f64::from(i) / f64::from(n);
                last = draft.split_edge(last, t).unwrap().1;
            }
            draft
                .finish(&Document::default())
                .map_err(|u| u.cause)
                .unwrap()
                .0
        };
        let long = cut(&b, rail, 200);
        let used = metered(|m, cx| {
            assert!(after(&long, f, m, cx)?.is_some());
            Ok(())
        });
        assert!(used >= plain.1 + 199 && used <= plain.1 + 2 * 200, "{used}");
        let own = b.face(f).unwrap().uses().map(scx_brep::Use::edge);
        let own = own.filter(|e| matches!(e.shape(), EdgeShape::Curve { .. }));
        for e in own.map(Edge::id).collect::<Vec<_>>() {
            let many = cut(&b, e, 200);
            let (made, used) = on(u64::MAX, false, |m, cx| after(&many, f, m, cx));
            assert!(made.unwrap().is_none());
            assert!(used <= 8, "{used}");
        }
    }

    /// Twice the slots cost twice the reading, whether the body is offset whole or its faces are moved: no
    /// turn is looked for in all the others.
    #[test]
    fn many_turns_cost_in_their_number() {
        let bodies: Vec<Brep> = with_cx(&Stop::new(), |cx| [4, 8].map(|n| slots(n, cx)).into());
        let mut whole = Vec::new();
        let mut moved = Vec::new();
        for (b, n) in bodies.iter().zip([4, 8]) {
            assert_eq!(tori(b).len(), 4 * n);
            let asked: BTreeMap<FaceId, Length> = b.faces().map(|f| (f.id(), mm(-1.))).collect();
            let own = OwnSurfaces::new();
            let ask = |m: &mut Budget, cx: &mut Cx<'_>| {
                super::super::mitred::groups(b, &own, &asked, &mut Stars::default(), m, cx)
                    .map(|g| g.len())
            };
            // a slot's eight rounds and four turns
            assert_eq!(on(u64::MAX, false, ask).0.unwrap(), 12 * n);
            whole.push(metered(ask));
            let turns: Vec<Carried> = tori(b)
                .into_iter()
                .filter_map(|f| on(u64::MAX, false, |m, cx| alone(b, f, m, cx)).0.unwrap())
                .map(|t| Carried {
                    face: t.rounds[0],
                    supports: [t.rounds[0]; 2],
                    ..t.carried(AskSize::Radius(mm(0.5)))
                })
                .collect();
            let has: BTreeSet<FaceId> = turns.iter().map(|c| c.face).collect();
            let reach = |m: &mut Budget, cx: &mut Cx<'_>| {
                let mut reach = Reach::default();
                let none = BTreeMap::new();
                let more = reached(b, &none, (&turns, &has), &mut reach, m, cx)?;
                assert_eq!(reach.turns.len(), 4 * n);
                // asked again with nothing new it reads nothing, its misses included
                let before = m.used();
                assert!(reached(b, &none, (&turns, &has), &mut reach, m, cx)?.is_empty());
                assert_eq!(m.used(), before);
                Ok(more.len())
            };
            moved.push(metered(reach));
        }
        for cost in [whole, moved] {
            assert!(2 * cost[1] <= 5 * cost[0], "{cost:?}");
        }
    }
}
