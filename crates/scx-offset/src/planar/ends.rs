// Written for solidcorex. Apache-2.0.
//! The faces a moved face takes with it where it passes the end of a hole or a boss in it
//! (rows PF8476 and PF8492).
//!
//! A moved face sweeps its own region, which has a gap where a hole opens on it or a boss
//! stands on it. Past the hole's floor, or the boss's top, nothing is left in the gap: at that
//! height the floor lies in the face's plane, the two are one face, and one face goes on. The
//! raw offset of the asked faces alone keeps the gap instead, so a post stays under the floor,
//! or a pit over the boss. Here the floor is found from the body as it stands, and asked to go
//! to the moved face's plane too. The raw offset then has no gap, and the fill rule does the
//! rest.
//!
//! **Which faces.** The moved face is a front that starts at each of its inner loops and
//! climbs the walls there, the way the move goes. It crosses an edge once it is as far as the
//! edge's nearest point. A face that turns the same way as the moved one (a *tread*) joins
//! where the front comes to it no later than its own height. So a floor under a deeper floor
//! joins in its turn, but not the top of a pin that stands on the floor (the front meets the
//! pin's foot, already past its top), nor the floor of a hole down a boss (the front comes to
//! the hole at the boss's top, past the floor).
//!
//! **Not joined.**
//! - One that stands in the gap and touches its walls: a rib on the floor, alone or with a pin (row
//!   PF8789), and the other way about the floor of a slot open to a boss's side. It is told from a
//!   ledge by its outline ([`Front::stands`]). A bar that hangs on the gap's walls alone stays as long as
//!   the front leaves them some of it, and goes along from there, as it would be loose.
//! - One in the moved face's own plane from the start, or off it by less than the resolution: the two halves of a
//!   face cut by a line (row PF14074). It isn't passed. It stays and gets step walls, but for one that a cut leaves
//!   with no stock under it, nor under what it meets in the plane, which goes along as what hangs does.
//! - A tread beside the moved face's outer outline: a step's shelf, the plate a boss stands
//!   on, a notch in the side. The face keeps its own footprint there and passes it by
//!   (rulings D108 and D129, rows PF7508 and PF7643).
//! - The stock seen through a hole that goes all through a post and ends where the post does:
//!   a tube's end pushed into the plate cuts a ring (D129 again). The post ends there only where
//!   its whole foot does, all round: a wall that runs on down beside a tab makes no post of it.
//! - Where the move adds, one reached through a window: from a wall's outline into a hole of that
//!   wall. A slot through a boss is left as it is, passed or not.
//! - One that has no part in the gap.
//! - Where the move adds, one with material over all of it before the target (a hole in what is
//!   over it is open): the floor of a
//!   slot through a boss. The boss goes on over it, and the slot is left as a void, as a bore
//!   is. Where the move cuts, what lies past the floor goes in any case.
//!
//! **Refused** ([`MoveRefusal::PassesEnd`]): a joined tread that reaches out past the moved face's own
//! outline (a boss with an arm over the plate's side), which moved whole would take along
//! what the face never sweeps.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::Convexity;
use scx_brep::{Brep, Face, FaceId, FaceSide, Loop, RegionId, Use, VertexId};
use scx_local::{LocalRefusal, MoveRefusal};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::tol::least_apart_along;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};

use super::{
    Arranged, Cover, In, SAME_DIR, SQUARE, arrange, clip, exhausted, get, inputs, sampled, wind,
};
use crate::error::OffsetError;

/// A loop of the body: its face and its place in it.
pub(crate) type At = (FaceId, usize);

/// `asks` on `body` with the faces that go along with them (module docs), or `None` where
/// none does and none is left standing on the gap's walls, or `body` is not the winding path's input.
///
/// # Errors
///
/// [`MoveRefusal::PassesEnd`] where a face that goes along reaches past the moved face's outline, or the
/// cut comes to another solid of the body; [`OffsetError::Exhausted`];
/// [`OffsetError::Stopped`].
pub(crate) fn past_ends(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<(FaceId, Length)>>, OffsetError> {
    let tol = body.resolution().zone().mm();
    // The cheap reading first: only a face with a loop inside another has a gap.
    let gapped = |f: FaceId| body.face(f).is_some_and(|f| f.loops().nth(1).is_some());
    if !asks.iter().any(|&(f, d)| d.mm().abs() > tol && gapped(f)) {
        return Ok(None);
    }
    let Some(ins) = inputs(body, asks) else {
        return Ok(None);
    };
    let ins: BTreeMap<FaceId, In> = ins.into_iter().map(|i| (i.id, i)).collect();
    // How far each face that goes along moves out along its normal: the farthest of the faces
    // that take it.
    let mut along: BTreeMap<FaceId, f64> = BTreeMap::new();
    let mut stood = false;
    for &(f, _) in asks {
        let Some(front) = Front::of(body, &ins, f, tol) else {
            continue;
        };
        let (treads, left) = front.joined(budget, stop)?;
        stood |= left;
        for (g, d) in treads {
            let far = along.entry(g).or_insert(d);
            if d * front.way > *far * front.way {
                *far = d;
            }
        }
    }
    // The footprint cut would take what stands on a wall of the hole for a post under it.
    if along.is_empty() && !stood {
        return Ok(None);
    }
    let kept = asks.iter().filter(|a| !along.contains_key(&a.0)).copied();
    let taken = along.iter().map(|(&f, &d)| (f, Length::from_mm(d)));
    Ok(Some(kept.chain(taken).collect()))
}

/// A moved face as it sweeps: heights are read from its plane along the way it goes.
struct Front<'b> {
    body: &'b Brep,
    ins: &'b BTreeMap<FaceId, In>,
    me: In,
    face: Face<'b>,
    /// `1` where it moves out along its normal (the move adds), `-1` where it moves in.
    way: f64,
    /// How far it goes.
    travel: f64,
    x: Vec3,
    y: Vec3,
    tol: f64,
    /// A face nearer its plane than this lies in it: the resolution, less the rounding of the two heights. A step of
    /// exactly the resolution is one (D190).
    thin: f64,
}

/// How a face stands to the front.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Turn {
    /// It faces as the moved face does.
    Tread,
    /// It faces the other way.
    Lid,
    Wall,
}

/// A loop as a polygon in the front's plane.
type Outline = Vec<Point2>;

/// The treads that join a front, each with its distance along its normal, and whether one stands.
type Joined = (Vec<(FaceId, f64)>, bool);

impl<'b> Front<'b> {
    fn of(body: &'b Brep, ins: &'b BTreeMap<FaceId, In>, f: FaceId, tol: f64) -> Option<Self> {
        let me = *ins.get(&f)?;
        if me.d.abs() <= tol {
            return None;
        }
        let hint = if me.n.x.abs() < 0.6 { Vec3::X } else { Vec3::Y };
        let frame = Frame::new((me.n * me.h).to_point(), me.n, hint)?;
        let thin = body.bounding_box().and_then(|b| {
            let (lo, hi) = (b.min(), b.max());
            let far = [(lo.x, hi.x), (lo.y, hi.y), (lo.z, hi.z)];
            let far = far.map(|(a, b)| a.abs().max(b.abs()));
            least_apart_along(body.resolution(), me.n, far)
        });
        Some(Self {
            body,
            ins,
            me,
            face: body.face(f)?,
            way: me.d.signum(),
            travel: me.d.abs(),
            x: frame.x().as_vec(),
            y: frame.y().as_vec(),
            tol,
            thin: thin.map_or(tol, Length::mm),
        })
    }

    fn height(&self, p: Vec3) -> f64 {
        (self.me.n.dot(p) - self.me.h) * self.way
    }

    fn flat(&self, p: Vec3) -> Point2 {
        Point2::new(p.dot(self.x), p.dot(self.y))
    }

    fn turn(&self, g: &In) -> Turn {
        if (g.n - self.me.n).max_dimension() <= SAME_DIR {
            Turn::Tread
        } else if (g.n + self.me.n).max_dimension() <= SAME_DIR {
            Turn::Lid
        } else {
            Turn::Wall
        }
    }

    /// The treads that join the front, each with its distance along its normal to the front's
    /// target, and whether one it came to stands instead. Every inner loop is its own gap.
    fn joined(&self, budget: &mut Budget, stop: &Stop) -> Result<Joined, OffsetError> {
        let mut all: Vec<(FaceId, f64)> = Vec::new();
        let mut stood = false;
        for gap in self.face.loops().filter(|l| !outer(*l)) {
            let (treads, left) = self.climbed(gap, budget, stop)?;
            stood |= left;
            for (tread, d) in treads {
                if !all.iter().any(|a| a.0 == tread) {
                    all.push((tread, d));
                }
            }
        }
        if !all.is_empty() || stood {
            self.alone()?;
        }
        Ok((all, stood))
    }

    /// The treads the front comes to from the loop `gap` and joins, by the least height at
    /// which it can come to each loop of a face; and whether one it comes to stands instead.
    fn climbed(
        &self,
        gap: Loop<'b>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Joined, OffsetError> {
        let mut out = Vec::new();
        let mut stood = false;
        let mut hung: BTreeSet<FaceId> = BTreeSet::new();
        // The walls round the gap: past them is stock the front takes.
        let mut round = self.round(gap.uses().flat_map(across).map(Loop::face));
        // The loops the front has yet to climb, and those it has.
        let mut open: BTreeMap<At, f64> = BTreeMap::new();
        let mut done: BTreeSet<At> = BTreeSet::from([at(gap)]);
        self.cross(gap, 0.0, &mut open);
        loop {
            stop.check().map_err(|_| OffsetError::Stopped)?;
            let next = open
                .iter()
                .min_by(|a, b| a.1.total_cmp(b.1))
                .map(|(&l, &level)| (l, level));
            let Some((by, level)) = next else {
                // What hangs goes as a whole: a part of it that stays would be loose.
                let sent = |g: &In| (g.h - self.me.h + g.d) * self.way;
                let goes = |f: &FaceId| {
                    out.iter().any(|(t, _)| t == f)
                        || (self.ins.get(f)).is_some_and(|g| sent(g) >= self.travel - self.tol)
                };
                if !hung.iter().all(goes) {
                    return Err(self.refused());
                }
                return Ok((out, stood));
            };
            open.remove(&by);
            let id = by.0;
            if !done.insert(by) {
                continue;
            }
            budget.charge(1).map_err(exhausted)?;
            let (Some(face), Some(g)) = (self.body.face(id), self.ins.get(&id)) else {
                continue;
            };
            if id == self.me.id {
                continue;
            }
            if self.turn(g) == Turn::Tread {
                let own = (g.h - self.me.h) * self.way;
                // where an asked tread goes itself
                let goes = own + g.d * self.way;
                // In the moved face's plane from the start: nothing passes it, and it stays.
                let beside = own.abs() < self.thin;
                if beside && self.way > 0.0 {
                    continue;
                }
                if level <= own + self.tol
                    && goes < self.travel - self.tol
                    && !self.stands_on(own, g.d)
                    && self.takes(gap, face, own, budget, stop)?
                {
                    // What a cut leaves of it with no stock under it would hang loose: that is for `held`.
                    if beside && self.borne(face, budget, stop)? {
                        stood = true;
                        continue;
                    }
                    let (stands, walls) = self.stands(face, own, &round)?;
                    match self.held(face, own, &round, budget, stop)? {
                        Some(tops) => hung.extend(tops),
                        None if stands => {
                            stood = true;
                            continue;
                        }
                        None => {}
                    }
                    round.extend(self.round(walls.into_iter()));
                    out.push((id, self.me.h + self.me.d - g.h));
                    // One face with the front now: it goes on from every loop.
                    for l in face.loops() {
                        done.insert(at(l));
                        self.cross(l, own, &mut open);
                    }
                }
                continue;
            }
            // A wall that moves itself carries the gap elsewhere.
            if g.d != 0.0 {
                continue;
            }
            for l in face.loops() {
                // Round the loop it came by, and from a hole in the face out to its outline.
                // In at a window only where it cuts: what is found there beside the gap has no
                // part in it, and a bar across the gap has.
                if at(l) == by || outer(l) || self.way < 0.0 {
                    done.insert(at(l));
                    self.cross(l, level, &mut open);
                }
            }
        }
    }

    /// Whether the tread `face` at `own`, with the treads of its plane it meets, stands in the gap
    /// rather than narrows it. Its outline is wall of the gap in some parts and the drop into what is left of the
    /// gap in the others (the rise out of it, where the move adds). A ledge has the drop on one side,
    /// straight or round the hole left, and fills a wall of the gap from one neighbour wall to the other.
    /// The side of something higher that stands in the gap is no wall of it: `round` has those ([`Front::round`]).
    /// A rib or a pin has the drop round itself: one run of drops turns about the tread, or two part the gap
    /// and neither turns back. What fills no wall is no ledge either: a wedge in a corner, ribs that cross,
    /// and, the same shape, a floor with a hole in each corner. Holes inside the outline say nothing.
    ///
    /// A block that fills a wall is the same shape as a ledge, and is read as one.
    ///
    /// # Errors
    ///
    /// [`MoveRefusal::PassesEnd`] where the outline meets itself at a corner.
    fn stands(
        &self,
        face: Face<'b>,
        own: f64,
        round: &BTreeSet<FaceId>,
    ) -> Result<(bool, Vec<Face<'b>>), OffsetError> {
        let (sides, walls) = self.sides(face, own, round)?;
        let last = sides.iter().cycle().skip(sides.len().saturating_sub(1));
        let Some(first) = sides
            .iter()
            .zip(last)
            .position(|(s, b)| s.is == Is::Drop && b.is != Is::Drop)
        else {
            // Drops all round, or none.
            return Ok((!walls.is_empty(), walls));
        };
        // Runs of drops and of what is no drop in turn, the first of drops.
        let mut runs: Vec<(bool, Vec<Side>)> = Vec::new();
        for &side in sides.iter().cycle().skip(first).take(sides.len()) {
            let drop = side.is == Is::Drop;
            match runs.last_mut() {
                Some((is, run)) if *is == drop => run.push(side),
                _ => runs.push((drop, vec![side])),
            }
        }
        for (_, run) in &mut runs {
            *run = straight(run, self.tol);
        }
        let drops = runs.iter().filter(|r| r.0);
        let turns: Vec<f64> = drops.map(|r| turning(&r.1, self.tol)).collect();
        let turned = turns.iter().any(|&t| t > 0.0);
        let parts = turns.iter().filter(|&&t| t >= 0.0).count() > 1;
        // A wall of the gap between two other sides in one run.
        let filled = runs.iter().filter(|r| !r.0).any(|(_, run)| {
            let mut inner = run.iter().skip(1).take(run.len().saturating_sub(2));
            inner.any(|s| s.is == Is::Wall)
        });
        Ok((turned || parts || !filled, walls))
    }

    /// The faces `walls` round the gap and those that carry them on: across any edge the other pieces of a
    /// wall cut in its own plane, and across an edge that is level and convex, as from a bevel to the wall
    /// under it. Every wall set [`Front::sides`] and [`Front::held`] read is made here.
    fn round(&self, walls: impl Iterator<Item = Face<'b>>) -> BTreeSet<FaceId> {
        let mut next: Vec<Face<'b>> = walls.collect();
        let mut all = BTreeSet::new();
        while let Some(f) = next.pop() {
            if f.id() == self.me.id || !all.insert(f.id()) {
                continue;
            }
            let Some(of) = self.ins.get(&f.id()) else {
                continue;
            };
            for u in f.uses() {
                let [a, b] = [u.start(), u.end()].map(|v| self.height(v.point().to_vec()));
                let bevel = (a - b).abs() <= self.tol
                    && scx_bodyq::convex_mid(self.body, u.edge().id(), scx_num::math::EFF_ZERO_RAD)
                        .is_ok_and(|c| c == Convexity::Convex);
                let on = |g: &Face<'b>| {
                    self.ins.get(&g.id()).is_some_and(|g| {
                        // They share an edge, so one way is one plane.
                        let piece = (g.n - of.n).max_dimension() <= SAME_DIR;
                        self.turn(g) != Turn::Tread && (piece || bevel)
                    })
                };
                next.extend(across(u).map(Loop::face).filter(on));
            }
        }
        all
    }

    /// The outline of the tread `face` at `own` and the treads it meets in its plane, as one, each side
    /// left to right with the tread on its left; and the walls it drops down.
    fn sides(
        &self,
        face: Face<'b>,
        own: f64,
        round: &BTreeSet<FaceId>,
    ) -> Result<(Vec<Side>, Vec<Face<'b>>), OffsetError> {
        let level = |f: Face<'b>| {
            self.ins.get(&f.id()).is_some_and(|g| {
                self.turn(g) == Turn::Tread
                    && ((g.h - self.me.h) * self.way - own).abs() <= self.tol
            })
        };
        let mut group = BTreeSet::from([face.id()]);
        let mut next = vec![face];
        // Each side by the vertex it starts at.
        let mut from: BTreeMap<VertexId, (Use<'b>, Face<'b>)> = BTreeMap::new();
        while let Some(f) = next.pop() {
            for u in f.uses() {
                let Some(over) = across(u).next().map(Loop::face) else {
                    return Err(self.refused());
                };
                if level(over) {
                    if group.insert(over.id()) {
                        next.push(over);
                    }
                } else if from.insert(u.start().id(), (u, over)).is_some() {
                    // The outline meets itself at a corner.
                    return Err(self.refused());
                }
            }
        }
        // The loop round the most is the outline; the others are holes in it.
        let mut best: (f64, Vec<(Use<'b>, Face<'b>)>) = (0.0, Vec::new());
        while let Some((_, mut side)) = from.pop_first() {
            let start = side.0.start().id();
            let mut lp = vec![side];
            while side.0.end().id() != start {
                side = from
                    .remove(&side.0.end().id())
                    .ok_or_else(|| self.refused())?;
                lp.push(side);
            }
            let pts: Vec<Point2> = lp
                .iter()
                .map(|(u, _)| self.flat(u.start().point().to_vec()))
                .collect();
            let o = get(&pts, 0, Point2::new(0.0, 0.0));
            let area: f64 = pts
                .iter()
                .zip(pts.iter().cycle().skip(1))
                .map(|(&a, &b)| (a - o).cross(b - o))
                .sum();
            if area.abs() > best.0.abs() {
                best = (area, lp);
            }
        }
        let (area, lp) = best;
        let mut walls = Vec::new();
        let mut sides: Vec<Side> = lp
            .into_iter()
            .map(|(u, wall)| {
                let [a, b] = [u.start(), u.end()].map(|v| self.flat(v.point().to_vec()));
                let way = b - a;
                let n = self.ins.get(&wall.id()).map_or(self.me.n, |g| g.n);
                // The wall looks away from the tread where it drops from it.
                let away = way.cross(Vec2::new(n.dot(self.x), n.dot(self.y))) * -area.signum();
                let drop = away * -self.way > 0.0;
                if drop {
                    walls.push(wall);
                }
                let is = if drop {
                    Is::Drop
                } else if round.contains(&wall.id()) {
                    Is::Wall
                } else {
                    Is::Other
                };
                Side { way, is }
            })
            .collect();
        if area < 0.0 {
            sides.reverse();
            for s in &mut sides {
                s.way = -s.way;
            }
        }
        Ok((sides, walls))
    }

    /// The treads of what hangs in the gap with `face`, a tread at `own`, once the front is through; `None`
    /// where it is held: under some place of one of them the stock goes on down to the front's target. They
    /// are found by the faces that meet from `face` on, but for the walls `round` the gap, whose stock is
    /// gone above the target. What a move adds leaves is a space, which nothing need hold.
    ///
    /// # Errors
    ///
    /// [`MoveRefusal::PassesEnd`] where it goes on past the target without such a place, on a leaning leg;
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    fn held(
        &self,
        face: Face<'b>,
        own: f64,
        round: &BTreeSet<FaceId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<FaceId>>, OffsetError> {
        if self.way > 0.0 || self.stock_under(face, own, budget, stop)? {
            return Ok(None);
        }
        let mut tops = vec![face.id()];
        let mut seen = BTreeSet::from([face.id(), self.me.id]);
        let mut next = vec![face];
        let mut past = false;
        while let Some(f) = next.pop() {
            for g in f.uses().flat_map(across).map(Loop::face) {
                if round.contains(&g.id()) || !seen.insert(g.id()) {
                    continue;
                }
                budget.charge(1).map_err(exhausted)?;
                let deep = g
                    .uses()
                    .map(|u| self.height(u.start().point().to_vec()))
                    .fold(f64::NEG_INFINITY, f64::max);
                past |= deep > self.travel + self.tol;
                if self
                    .ins
                    .get(&g.id())
                    .is_some_and(|g| self.turn(g) == Turn::Tread)
                {
                    if deep >= self.travel - self.tol {
                        past = true;
                    } else if self.stock_under(g, deep, budget, stop)? {
                        return Ok(None);
                    } else {
                        tops.push(g.id());
                    }
                }
                next.push(g);
            }
        }
        if past {
            return Err(self.refused());
        }
        Ok(Some(tops))
    }

    /// Whether there is stock down to the front's target somewhere under the tread `face` in the moved face's plane,
    /// or under one that stays and that it meets there, edge by edge: a line alone parts nothing.
    fn borne(&self, face: Face<'b>, budget: &mut Budget, stop: &Stop) -> Result<bool, OffsetError> {
        let mut seen = BTreeSet::from([face.id(), self.me.id]);
        let mut next = vec![face];
        while let Some(f) = next.pop() {
            stop.check().map_err(|_| OffsetError::Stopped)?;
            let Some(own) = self.ins.get(&f.id()).map(|g| (g.h - self.me.h) * self.way) else {
                continue;
            };
            if self.stock_under(f, own, budget, stop)? {
                return Ok(true);
            }
            for u in f.uses() {
                budget.charge(1).map_err(exhausted)?;
                next.extend(across(u).map(Loop::face).filter(|g| {
                    let stays = self.ins.get(&g.id()).is_some_and(|g| {
                        let off = (g.h - self.me.h).abs();
                        g.d == 0.0 && self.turn(g) == Turn::Tread && off < self.thin
                    });
                    stays && seen.insert(g.id())
                }));
            }
        }
        Ok(false)
    }

    /// Whether somewhere under the tread `face` at `own` there is stock all the way to the front's target.
    fn stock_under(
        &self,
        face: Face<'b>,
        own: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let under = self.between(own, |looks| looks > SQUARE);
        if under.is_empty() {
            return Ok(true);
        }
        let tread = self.loops(face);
        let lines: Vec<&Outline> = tread.iter().collect();
        let cells = cells(&lines, &under, self.tol, budget, stop)?;
        let on = |q: Point2| tread.iter().map(|l| wind(l, q)).sum::<i32>() != 0;
        Ok(cells
            .iter()
            .any(|&q| on(q) && under.iter().all(|f| open(f, q))))
    }

    /// The loops of `face` in the front's plane.
    fn loops(&self, face: Face<'b>) -> Vec<Outline> {
        let flat = |u: Use<'b>| self.flat(u.start().point().to_vec());
        face.loops().map(|l| l.uses().map(flat).collect()).collect()
    }

    /// Whether the move cuts and every wall at the moved face's outline ends at `own` on
    /// treads, along the whole of its line there: the face is the end of a post, and what a hole
    /// through the post shows there is the stock it stands on. The treads must go where that stock
    /// does, `d` along their normal: a foot that moves off is none.
    fn stands_on(&self, own: f64, d: f64) -> bool {
        self.way < 0.0
            && self.face.loops().filter(|l| outer(*l)).all(|l| {
                let foot = self.carried(l, own);
                let next = foot.iter().cycle().skip(1);
                l.uses().zip(foot.iter().zip(next)).all(|(u, (&a, &b))| {
                    across(u).all(|wall| self.ends_along(wall, (own, d), [a, b]))
                })
            })
    }

    /// Whether the edges of `wall` with a tread at `own` that moves by `d` cover the line from `a` to
    /// `b` there.
    fn ends_along(&self, wall: Loop<'b>, (own, d): (f64, f64), [a, b]: [Point2; 2]) -> bool {
        let long = (b - a).length();
        if long <= self.tol {
            return true;
        }
        let dir = (b - a) / long;
        let tread = |l: Loop<'b>| {
            self.ins.get(&l.face().id()).is_some_and(|g| {
                self.turn(g) == Turn::Tread
                    && ((g.h - self.me.h) * self.way - own).abs() <= self.tol
                    && (g.d - d).abs() <= self.tol
            })
        };
        let mut parts: Vec<[f64; 2]> = wall
            .uses()
            .filter(|&u| across(u).any(tread))
            .filter_map(|u| {
                let ends = [u.start(), u.end()].map(|v| self.flat(v.point().to_vec()) - a);
                let off = ends.iter().any(|e| dir.cross(*e).abs() > self.tol);
                let [s, t] = ends.map(|e| dir.dot(e));
                (!off).then(|| [s.min(t), s.max(t)])
            })
            .collect();
        parts.sort_by(|p, q| p[0].total_cmp(&q[0]));
        let reach = parts.iter().fold(
            0.0,
            |far: f64, &[s, t]| {
                if s <= far + self.tol { far.max(t) } else { far }
            },
        );
        reach >= long - self.tol
    }

    /// Notes the loops across the edges of `l`, each at the height the front, now at `level`,
    /// can cross to it.
    fn cross(&self, l: Loop<'b>, level: f64, open: &mut BTreeMap<At, f64>) {
        for u in l.uses() {
            let ends = [u.start(), u.end()].map(|v| self.height(v.point().to_vec()));
            let near = ends[0].min(ends[1]).max(level);
            if near >= self.travel - self.tol {
                continue;
            }
            for l in across(u) {
                let to = open.entry(at(l)).or_insert(near);
                *to = to.min(near);
            }
        }
    }

    /// Whether the front takes the tread `face` at the height `own` along: it has a part in
    /// the gap `gap`, and where the move adds, a part with nothing over it before the target.
    fn takes(
        &self,
        gap: Loop<'b>,
        face: Face<'b>,
        own: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let tread = self.loops(face);
        let room = self.carried(gap, own);
        let outline: Vec<Outline> = self
            .face
            .loops()
            .filter(|l| outer(*l))
            .map(|l| self.carried(l, own))
            .collect();
        let over = if self.way > 0.0 {
            self.between(own, |looks| looks < -SQUARE)
        } else {
            Vec::new()
        };
        let lines: Vec<&Outline> = tread.iter().chain([&room]).chain(&outline).collect();
        let cells = cells(&lines, &over, self.tol, budget, stop)?;
        let on = |q: Point2| tread.iter().map(|l| wind(l, q)).sum::<i32>() != 0;
        let taken = cells
            .iter()
            .any(|&q| on(q) && wind(&room, q) != 0 && over.iter().all(|f| open(f, q)));
        if taken
            && cells
                .iter()
                .any(|&q| on(q) && outline.iter().all(|l| wind(l, q) == 0))
        {
            return Err(self.refused());
        }
        Ok(taken)
    }

    /// The faces between `own` and the front's target, clipped to there, each by its loops: those that
    /// `takes` chooses by how far they look the way the front goes, `-1` straight back at it.
    fn between(&self, own: f64, takes: impl Fn(f64) -> bool) -> Vec<Vec<Cover>> {
        let mut covers = Vec::new();
        for face in self.body.faces() {
            let taken = self
                .ins
                .get(&face.id())
                .is_some_and(|g| takes(g.n.dot(self.me.n) * self.way));
            if !taken {
                continue;
            }
            let mut loops = Vec::new();
            for l in face.loops() {
                let mut pts: Vec<Vec3> = l.uses().map(|u| u.start().point().to_vec()).collect();
                for (level, above) in [(own, true), (self.travel, false)] {
                    let ids: Vec<usize> = (0..pts.len()).collect();
                    let side: Vec<f64> = pts
                        .iter()
                        .map(|&p| {
                            let s = self.height(p) - level;
                            if s.abs() <= self.tol { 0.0 } else { s }
                        })
                        .collect();
                    pts = clip(&ids, &pts, &side, above).0;
                }
                if pts.len() >= 3 {
                    loops.push(Cover::new(pts.iter().map(|&p| self.flat(p)).collect()));
                }
            }
            if !loops.is_empty() {
                covers.push(loops);
            }
        }
        covers
    }

    /// The loop `l` of the moved face as it stands once the front is at `at`: each corner run
    /// along the line its two walls meet in, or straight up the wall where they are parallel.
    fn carried(&self, l: Loop<'b>, at: f64) -> Outline {
        let uses: Vec<Use<'b>> = l.uses().collect();
        let walls: Vec<Vec3> = uses
            .iter()
            .map(|&u| {
                across(u)
                    .next()
                    .and_then(|l| self.ins.get(&l.face().id()))
                    .map_or(self.me.n, |g| g.n)
            })
            .collect();
        let k = uses.len();
        uses.iter()
            .enumerate()
            .map(|(i, u)| {
                let wall = get(&walls, i, self.me.n);
                let line = get(&walls, (i + k - 1) % k, self.me.n).cross(wall);
                let up = self.me.n - wall * wall.dot(self.me.n);
                let step = [line, up]
                    .into_iter()
                    .map(|to| (to, to.dot(self.me.n) * self.way))
                    .find(|(_, rise)| rise.abs() > SQUARE)
                    .map_or(self.me.n * (self.way * at), |(to, rise)| to * (at / rise));
                self.flat(u.start().point().to_vec() + step)
            })
            .collect()
    }

    /// The refusal of the move: it passes an end that cannot go along.
    fn refused(&self) -> OffsetError {
        let faces = vec![self.me.id];
        OffsetError::Local(LocalRefusal::Move(MoveRefusal::PassesEnd { faces }).into())
    }

    /// Refuses a cut that comes to another solid of the body: the fill rule would cut it too,
    /// though nobody picked it. Read by boxes, so it may refuse one it only passes near.
    fn alone(&self) -> Result<(), OffsetError> {
        if self.way > 0.0 {
            return Ok(());
        }
        let own = solid_of(self.face);
        let start = self.face.bounding_box();
        let swept = start.map(|b| {
            let go = self.me.n * (self.way * self.travel);
            b.corners()
                .iter()
                .filter_map(|&c| Extent3d::from_corners(c + go, c + go))
                .fold(b, Extent3d::union)
        });
        let meets = |f: Face<'_>| match (swept, f.bounding_box()) {
            (Some(a), Some(b)) => !a.are_disjoint(&b, self.tol),
            _ => true,
        };
        if self.body.faces().any(|f| solid_of(f) != own && meets(f)) {
            return Err(self.refused());
        }
        Ok(())
    }
}

/// Whether the face whose loops are `f` leaves `q` free: by all its loops together, as a hole in it is open.
fn open(f: &[Cover], q: Point2) -> bool {
    f.iter().map(|c| wind(&c.pts, q)).sum::<i32>() == 0
}

/// A side of a tread's outline, the way it runs.
#[derive(Clone, Copy)]
struct Side {
    way: Vec2,
    is: Is,
}

/// What a tread's outline has at a side.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Is {
    /// The drop into what is left of the gap, or the rise out of it where the move adds.
    Drop,
    /// A wall round the gap.
    Wall,
    /// The side of something else that stands in the gap.
    Other,
}

/// `sides` in a row, those of one kind that run on as one within `tol` joined.
fn straight(sides: &[Side], tol: f64) -> Vec<Side> {
    let mut out: Vec<Side> = Vec::new();
    for &s in sides {
        let on = |p: Side| {
            let off = p.way.cross(s.way).abs();
            p.is == s.is && p.way.dot(s.way) > 0.0 && off <= tol * (p.way + s.way).length()
        };
        match out.last_mut() {
            Some(p) if on(*p) => p.way += s.way,
            _ => out.push(s),
        }
    }
    out
}

/// How far the line of the straight sides `run` turns to the left from its first to its last, in radians:
/// zero where the last runs as the first does, within `tol` over its length.
fn turning(run: &[Side], tol: f64) -> f64 {
    let turn: f64 = run
        .iter()
        .zip(run.iter().skip(1))
        .map(|(a, b)| scx_num::fmath::atan2(a.way.cross(b.way), a.way.dot(b.way)))
        .sum();
    let ends = run.first().zip(run.last());
    let short = ends.map_or(0.0, |(a, b)| a.way.length().min(b.way.length()));
    if turn.abs() * short <= tol { 0.0 } else { turn }
}

/// The loops across the edge of `u`.
pub(crate) fn across(u: Use<'_>) -> impl Iterator<Item = Loop<'_>> {
    let from = u.fin();
    u.edge()
        .uses()
        .filter(move |v| v.fin() != from)
        .map(Use::lp)
}

pub(crate) fn at(l: Loop<'_>) -> At {
    (l.face().id(), l.index())
}

/// Whether `l` bounds its face from outside, or cannot be shown not to.
pub(crate) fn outer(l: Loop<'_>) -> bool {
    l.record().is_outer(l.face().surface()) != Some(false)
}

/// The inner loops of the plane face `f` whose gap a cut of its footprint leaves standing by right:
/// a hole through a post that ends on the stock, all round, where every wall of the post does (as
/// in [`Front::stands_on`], on any body whose walls there are square to the face).
pub(crate) fn stock_behind(body: &Brep, f: FaceId) -> Vec<Loop<'_>> {
    let tol = body.resolution().zone().mm();
    let Some((face, (p, out))) = body
        .face(f)
        .and_then(|f| Some((f, crate::thin::outward_plane(f)?)))
    else {
        return Vec::new();
    };
    // How deep the treads across `u` lie.
    let treads = |u: Use<'_>| -> Vec<f64> {
        across(u)
            .filter(|l| l.face().id() != f)
            .filter_map(|l| crate::thin::outward_plane(l.face()))
            .filter(|(_, n)| (*n - out).max_dimension() <= SAME_DIR)
            .map(|(q, _)| (p - q).dot(out))
            .collect()
    };
    let part = |u: Use<'_>, own: f64| {
        let aside = |q: Point3| {
            let d = q - u.start().point();
            (d - out * d.dot(out)).length() <= tol
        };
        if across(u).any(|l| l.face().id() == f) {
            Some(Part::Top)
        } else if treads(u).iter().any(|z| (z - own).abs() <= tol) {
            Some(Part::Foot)
        } else if aside(u.end().point()) && u.edge().middle().is_some_and(aside) {
            Some(Part::Side)
        } else {
            None
        }
    };
    // Whether `wall` is the strip between its edge on the face and its foot at `own`, and no more:
    // one run of each, with sides straight down between them, or a loop of each.
    let ends = |wall: Loop<'_>, own: f64| {
        let mut runs = [0, 0];
        for l in wall
            .face()
            .loops()
            .filter(|l| at(*l) == at(wall) || outer(*l))
        {
            let Some(parts) = l.uses().map(|u| part(u, own)).collect::<Option<Vec<_>>>() else {
                return false;
            };
            for (n, is) in runs.iter_mut().zip([Part::Top, Part::Foot]) {
                let before = parts.iter().cycle().skip(parts.len().saturating_sub(1));
                let begun = parts
                    .iter()
                    .zip(before)
                    .filter(|(a, b)| **a == is && **b != is);
                *n += begun
                    .count()
                    .max(usize::from(parts.iter().all(|a| *a == is)));
            }
        }
        runs == [1, 1]
    };
    let all_end = |l: Loop<'_>, own: f64| l.uses().flat_map(across).all(|w| ends(w, own));
    let post = |own: f64| face.loops().filter(|l| outer(*l)).all(|l| all_end(l, own));
    face.loops()
        .filter(|l| !outer(*l))
        .filter(|&l| {
            l.uses()
                .flat_map(across)
                .flat_map(|w| w.face().uses())
                .flat_map(treads)
                .any(|own| all_end(l, own) && post(own))
        })
        .collect()
}

/// What an edge of a wall square to a face is to it: on the face, on a tread, or straight down.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Part {
    Top,
    Foot,
    Side,
}

/// The solid `face` bounds.
fn solid_of(face: Face<'_>) -> Option<RegionId> {
    [FaceSide::Front, FaceSide::Back]
        .map(|s| face.shell(s).region())
        .into_iter()
        .find(|r| r.is_solid())
        .map(scx_brep::Region::id)
}

/// A point in every cell that `lines` and the outlines of `over` part the plane into, but the
/// slivers the arrangement joins.
fn cells(
    lines: &[&Outline],
    over: &[Vec<Cover>],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Point2>, OffsetError> {
    let none = Point2::new(0.0, 0.0);
    let segs: Vec<[Point2; 2]> = lines
        .iter()
        .copied()
        .chain(over.iter().flatten().map(|c| &c.pts))
        .flat_map(|l| (0..l.len()).map(|i| [get(l, i, none), get(l, (i + 1) % l.len(), none)]))
        .collect();
    let Arranged { pieces, .. } = arrange(&segs, tol, budget, stop)?;
    budget
        .charge((pieces.len() * (segs.len() + 1)) as u64)
        .map_err(exhausted)?;
    let mut there = Vec::with_capacity(2 * pieces.len());
    for (k, &piece) in pieces.iter().enumerate() {
        let (l, r) = sampled(&pieces, k, piece, budget, stop)?;
        there.extend([l, r]);
    }
    Ok(there)
}
