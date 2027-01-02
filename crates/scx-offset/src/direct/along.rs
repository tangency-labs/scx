// Written for solidcorex. Apache-2.0.
//! The floors of holes and the tops of bosses that a moved flat face takes along, on a body with rounds
//! (rows PF8500 and PF8810): what [`crate::planar::past_ends`] does for a body of planes.
//!
//! The rule is that one's. A face that passes a hole's floor becomes one with it there and goes on as one,
//! so no post is left under the hole, and no pit over a boss. What stands in the hole stays, as tall as it
//! was (PF8769), and so does a hole down a boss.
//!
//! **How it is built.** Each floor that goes along (a *tread*) is moved first to the plane the face is asked
//! to go to, the one nearest that plane before the others, and the face itself last. Every move is the sweep
//! of the one footprint ([`advance_over`]), so what is on a floor is left out of it, whatever it is, and the
//! moves meet in one plane.
//!
//! A hole that opens into a space wider than itself has a roof on the way. Where something stands in that
//! space the face goes to the roof first and on from there, as the gap is another one below it.
//!
//! **Which treads.** A front starts at each inner loop of the face and climbs the walls there, over plane
//! walls and cylinders square to the face. It takes a tread it comes to no later than the tread's own height,
//! where the two share area. One the front comes to later is the top of something that stands.
//!
//! **What stands though the front comes to its top** touches the wall of the hole: a rib, a block in a
//! corner, a segment behind a chord. It is told from a ledge by the outline ([`Front::stands`]). In a round
//! hole only a tread that runs the whole way round is a ledge; elsewhere one that fills a plane wall from
//! neighbour to neighbour is too. A tread whose outline takes in a whole round between two walls and no whole
//! plane wall is neither, and is refused. solidcore 0.68 keeps a segment behind a chord standing (71387.7687
//! with the top at 45), and refuses every move past the hole's floor.
//!
//! **Refused** ([`scx_local::MoveRefusal::PassesEnd`]): a tread that reaches out past the face's outline; a
//! gap that ends in a cone, a ball or a leaning face, which leaves a post or a pit; a piece that would come
//! loose over a void (row PF8788).
//!
//! perf: a prism and a Boolean for each tread, besides the face's own.
use std::collections::BTreeMap;

use scx_bodyq::Convexity;
use scx_brep::{EdgeShape, Face, Loop, Use};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, RegionOp};
use scx_surface::Surface;

use super::pull::{Look, a_step, carried, foot, landed, on_planes, past_flush};
use super::shoulder::{
    Beside, Walls, advance, advance_over, heights, level, lump, neighbours, over_all, own_faces,
    passed, passes_end, pieces, profile,
};
use super::{BTreeSet, Brep, Cx, Done, FaceId, Moved, OffsetError};
use crate::planar::{At, across, at, outer};
use crate::thin::outward_plane;

/// How a face stands to the moved one.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    /// It faces as the moved face does.
    Tread,
    /// It faces the other way.
    Lid,
    /// A plane or a cylinder square to it.
    Wall,
    /// Anything else.
    Odd,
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

/// A side of a tread's outline, the tread on its left: the ways it sets out and ends, as long as it is,
/// and how far it turns to the left between them.
#[derive(Clone, Copy)]
struct Side {
    from: Vec3,
    to: Vec3,
    turn: f64,
    is: Is,
}

/// What a tread is to the front.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Stand {
    /// A floor or a ledge: it goes along.
    Joins,
    /// The top of something that stands.
    Stands,
}

/// What the front finds on its way from the inner loops of the face.
#[derive(Default)]
struct Found {
    /// The treads that go along, each with its distance from the face and that of the plane it is moved to:
    /// the target's, or the underside of what hangs in the gap.
    treads: BTreeMap<FaceId, (f64, f64)>,
    /// The corners of the loops in whose gap something stands that touches its walls.
    spared: Vec<Point3>,
    /// The nearest roof of a space wider than the gap over it, where something stands in that space.
    roof: Option<f64>,
}

/// A moved face as it sweeps. Heights are read from its plane along the way it goes.
struct Front<'b> {
    b: &'b Brep,
    face: Face<'b>,
    p: Point3,
    /// Its outward normal.
    out: Vec3,
    /// `1` where the move adds, `-1` where it cuts.
    way: f64,
    travel: f64,
    zone: f64,
    /// Its plane, and the region its outline bounds there.
    frame: Frame,
    outline: Region,
}

/// The one face of `asks` moved past the ends of holes in it or bosses on it, on a body with rounds, or raised
/// onto the top of a bored boss on any body; `None` where the ask is not such a one, `look` then telling what
/// was read for nets.
///
/// # Errors
///
/// [`scx_local::MoveRefusal::PassesEnd`] (module docs), the Booleans and the crossing check.
pub(crate) fn along(
    body: &Brep,
    asks: &[(FaceId, Length)],
    look: Look,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let &[(id, d)] = asks else {
        return Ok(None);
    };
    let (d, zone) = (d.mm(), body.resolution().zone().mm());
    let gapped = |f: Face<'_>| f.loops().len() > 1;
    if !d.is_finite() || d.abs() <= zone || !body.face(id).is_some_and(gapped) {
        return Ok(None);
    }
    // The winding route has settled a body of planes, but for a top it lands on.
    let flat = crate::planar::takes(body, asks);
    if flat && d < 0. {
        return Ok(None);
    }
    on_planes(body, asks, look, cx, |b, cx| {
        past_ends(b, (id, d), flat, cx)
    })
}

/// [`along`] of the face `id` by `d`, on `b` with its nets read, `flat` on a body of planes.
fn past_ends(
    b: &Brep,
    (id, d): (FaceId, f64),
    flat: bool,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let mut budget = cx.budget();
    let mut beside = Beside::default();
    let Some(end) = b.face(id) else {
        return Ok(None);
    };
    let square = super::end::scan(cx, &mut budget, |tick| {
        level(end, b, d.signum(), &mut beside, tick)
    })?;
    if square.and_then(Walls::square).is_none() {
        return Ok(None);
    }
    let Some((p, out)) = outward_plane(end) else {
        return Ok(None);
    };
    let travel = snapped(b, end, (p, out), d);
    let found = if flat {
        Found::default()
    } else {
        let front = Front::of(b, end, (p, out), (d.signum(), travel), cx, &mut budget)?;
        front.found(cx, &mut budget)?
    };
    if let Some(z) = found.roof {
        // The gap is wider from there on: the face goes that far, and on from there.
        let made = staged(b, (id, -z), z - travel, cx, &mut budget)?;
        return finish(b, (id, -travel), made, cx, &mut budget).map(Some);
    }
    if found.treads.is_empty() && found.spared.is_empty() && !onto(b, end, (p, out), d) {
        return Ok(None);
    }
    let stock = own_faces(b, end);
    let mut treads: Vec<(FaceId, (f64, f64))> = found.treads.into_iter().collect();
    treads.sort_by(|a, b| b.1.0.total_cmp(&a.1.0));
    let mut made: Option<Done<Moved>> = None;
    let at = |made: &Option<Done<Moved>>, f: FaceId| match made {
        None => Ok(f),
        Some(m) => match m.changes.faces.kept(f)[..] {
            [f] => Ok(f),
            _ => Err(super::topology(&[id])),
        },
    };
    let rest = |made: &Option<Done<Moved>>| {
        made.as_ref()
            .map_or_else(|| stock.clone(), |m| carried(m, &stock))
    };
    for (tread, (own, to)) in treads {
        let (f, stock) = (at(&made, tread)?, rest(&made));
        let on = made.as_ref().map_or(b, |m| &m.body);
        let go = d.signum() * (to - own);
        let rim = on.face(f).map_or_default(|f| pieces(f.uses()));
        let own = (f, &stock);
        let after = advance_over(on, own, (&rim, &found.spared), go, cx, &mut budget)
            .map_err(|e| named(e, id))?;
        made = Some(match made {
            None => after,
            Some(m) => m.then(after),
        });
    }
    let (f, stock) = (at(&made, id)?, rest(&made));
    let on = made.as_ref().map_or(b, |m| &m.body);
    let by = d.signum() * travel;
    let rounds = if d < 0. {
        foot(on, f, travel, &mut Beside::default(), &mut budget, cx)?.is_some()
    } else {
        false
    };
    let after = if rounds {
        // Rounds at the foot of its outline are used up with it.
        if !found.spared.is_empty() {
            return Err(passes_end(id));
        }
        cx.metered(&mut budget, |cx| {
            past_flush(on, &[(f, Length::from_mm(by))], cx)
        })
        .map_err(|e| named(e, id))?
        .ok_or_else(|| super::topology(&[id]))?
    } else {
        let own = on.face(f).map_or_default(|f| pieces(f.uses()));
        advance_over(on, (f, &stock), (&own, &found.spared), by, cx, &mut budget)
            .map_err(|e| named(e, id))?
    };
    let made = match made {
        None => after,
        Some(m) => m.then(after),
    };
    finish(b, (id, by), made, cx, &mut budget).map(Some)
}

/// `made`, the end `id` of `b` moved by `by`, checked, and with the faces it closed.
fn finish(
    b: &Brep,
    (id, by): (FaceId, f64),
    mut made: Done<Moved>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, OffsetError> {
    if loose(b, &[(id, by)], &made.body) {
        return Err(passes_end(id));
    }
    made.report.closed = passed(b, &[(id, by)], &made);
    cx.metered(budget, |cx| crate::join::gate_moved(&mut made.body, cx))?;
    Ok(made)
}

/// The end `id` of `b` moved in by `first` and then by `rest`, each by the rule for what it passes.
fn staged(
    b: &Brep,
    (id, first): (FaceId, f64),
    rest: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, OffsetError> {
    let mut go = |b: &Brep, f: FaceId, d: f64| {
        let asks = [(f, Length::from_mm(d))];
        if crate::planar::takes(b, &asks) {
            let done = cx.metered(budget, |cx| crate::join::offset_faces_looked(b, &asks, cx))?;
            return Ok(super::followed(done.kind()));
        }
        if let Some(made) = cx.metered(budget, |cx| along(b, &asks, Look::Caller, cx))? {
            return Ok(made);
        }
        if let Some(made) = cx.metered(budget, |cx| past_flush(b, &asks, cx))? {
            return Ok(made);
        }
        let own = b.face(f).map_or_default(|end| own_faces(b, end));
        advance(b, (f, &own), d, cx, budget)
    };
    let before = go(b, id, first).map_err(|e| named(e, id))?;
    let [at] = before.changes.faces.kept(id)[..] else {
        return Err(super::topology(&[id]));
    };
    let after = go(&before.body, at, rest).map_err(|e| named(e, id))?;
    Ok(before.then(after))
}

/// `e`, which may name a face of a stage, for the end `id` the caller knows.
fn named(e: OffsetError, id: FaceId) -> OffsetError {
    match e {
        OffsetError::Local(scx_local::LocalError::Refused(scx_local::LocalRefusal::Move(
            scx_local::MoveRefusal::PassesEnd { .. },
        ))) => passes_end(id),
        e => e,
    }
}

/// Whether `made`, `b` with the faces of `asks` moved, has more lumps than `b`, and more that lie clear over
/// the plane a face moved in went to: what stood in a hole of it over a void, and hangs in the air now (row
/// PF8788).
///
/// It is a screen: counts of lumps and the heights of vertices do not tell which piece came from which. Where
/// one move both parts a lump and uses up or joins others, the counts can cancel, and a round face can reach
/// lower than its vertices.
pub(crate) fn loose(b: &Brep, asks: &[(FaceId, f64)], made: &Brep) -> bool {
    if made.lumps().count() <= b.lumps().count() {
        return false;
    }
    let zone = b.resolution().zone().mm();
    asks.iter().filter(|a| a.1 < 0.).any(|&(f, d)| {
        let Some((p, out)) = b.face(f).and_then(outward_plane) else {
            return false;
        };
        let over = |b: &Brep| {
            let mut low = BTreeMap::new();
            for face in b.faces() {
                let Some(of) = lump(face) else { continue };
                let least = low.entry(of).or_insert(f64::INFINITY);
                for u in face.uses() {
                    *least = f64::min(*least, (u.start().point() - p).dot(out) - d);
                }
            }
            low.values().filter(|&&z| z >= -zone).count()
        };
        over(made) > over(b)
    })
}

/// Whether `end`, raised by `d`, comes to lie in the plane of the top of a boss on it that has a hole in it:
/// the two become one face round the hole (row PF8790).
fn onto(b: &Brep, end: Face<'_>, (p, out): (Point3, Vec3), d: f64) -> bool {
    let zone = b.resolution().zone().mm();
    let bored = |f: Face<'_>| {
        f.loops().len() > 1
            && outward_plane(f).is_some_and(|(q, n)| {
                n.dot(out) > 0.
                    && n.cross(out).length() <= 64. * f64::EPSILON
                    && ((q - p).dot(out) - d).abs() <= zone
            })
    };
    let gaps = end.loops().filter(|l| !outer(*l)).flat_map(Loop::uses);
    d > 0.
        && gaps
            .flat_map(across)
            .flat_map(|w| neighbours(w.face()))
            .filter(|&f| f != end.id())
            .filter_map(|f| b.face(f))
            .any(bored)
}

/// The size of `d`, or the level within the zone of it that `end` lands on.
fn snapped(b: &Brep, end: Face<'_>, (p, out): (Point3, Vec3), d: f64) -> f64 {
    if d < 0. {
        return landed(b, end.id(), -d, None);
    }
    let zone = b.resolution().zone().mm();
    let far = neighbours(end)
        .into_iter()
        .filter_map(|w| b.face(w))
        .flat_map(neighbours)
        .filter(|&g| g != end.id())
        .filter_map(|g| outward_plane(b.face(g)?))
        .filter(|(_, n)| n.cross(out).length() <= 64. * f64::EPSILON)
        .map(|(q, n)| ((q - p).dot(out), q, n))
        .filter(|&(z, q, n)| n.dot(out) < 0. || !a_step(b, (p, q), out, z - d))
        .map(|(z, ..)| z);
    far.filter(|z| (z - d).abs() <= zone)
        .min_by(|x, y| (x - d).abs().total_cmp(&(y - d).abs()))
        .unwrap_or(d)
}

impl<'b> Front<'b> {
    fn of(
        b: &'b Brep,
        face: Face<'b>,
        (p, out): (Point3, Vec3),
        (way, travel): (f64, f64),
        cx: &mut Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Self, OffsetError> {
        let Surface::Plane(s) = face.surface() else {
            return Err(super::topology(&[face.id()]));
        };
        let frame = *s.frame();
        let rim = pieces(face.loops().filter(|l| outer(*l)).flat_map(Loop::uses));
        let outline = profile(b, face.id(), &rim, &frame, cx, budget)?.region;
        Ok(Self {
            b,
            face,
            p,
            out,
            way,
            travel,
            zone: b.resolution().zone().mm(),
            frame,
            outline,
        })
    }

    fn kind(&self, f: Face<'_>) -> Kind {
        let eps = 64. * f64::EPSILON;
        match f.surface() {
            Surface::Plane(_) => match outward_plane(f) {
                Some((_, n)) if n.cross(self.out).length() <= eps => {
                    if n.dot(self.out) > 0. {
                        Kind::Tread
                    } else {
                        Kind::Lid
                    }
                }
                Some((_, n)) if n.dot(self.out).abs() <= eps => Kind::Wall,
                _ => Kind::Odd,
            },
            Surface::Cylinder(c) if c.frame().z().as_vec().cross(self.out).length() <= eps => {
                Kind::Wall
            }
            _ => Kind::Odd,
        }
    }

    /// The height of the plane `f`, a tread or a lid.
    fn own(&self, f: Face<'_>) -> Option<f64> {
        Some((outward_plane(f)?.0 - self.p).dot(self.out) * self.way)
    }

    fn refused(&self) -> OffsetError {
        passes_end(self.face.id())
    }

    fn found(&self, cx: &mut Cx<'_>, budget: &mut Budget) -> Result<Found, OffsetError> {
        let mut found = Found::default();
        // What a hole through a post shows where the post ends is the stock it stands on (D129).
        let behind: BTreeSet<At> = if self.way < 0. {
            crate::planar::stock_behind(self.b, self.face.id())
                .into_iter()
                .map(at)
                .collect()
        } else {
            BTreeSet::new()
        };
        for gap in self.face.loops().filter(|l| !outer(*l)) {
            if behind.contains(&at(gap)) {
                continue;
            }
            // A boss that goes on over the target is not passed, and what is open in it stays so.
            if self.way > 0. && over_all(gap, self.b, self.out, self.travel) {
                continue;
            }
            self.climb(gap, &mut found, cx, budget)?;
        }
        Ok(found)
    }

    /// Climbs from the loop `gap`, by the least height at which the front can come to each loop of a face.
    fn climb(
        &self,
        gap: Loop<'b>,
        found: &mut Found,
        cx: &mut Cx<'_>,
        budget: &mut Budget,
    ) -> Result<(), OffsetError> {
        let mut round = self.round(gap.uses().flat_map(across).map(Loop::face));
        let mut open: BTreeMap<At, f64> = BTreeMap::new();
        let mut done: BTreeSet<At> = BTreeSet::from([at(gap)]);
        // Whether every face on the way is read.
        let mut plain = self.cross(gap, 0., &mut open);
        let mut stood = false;
        let mut lids: Vec<(Face<'b>, f64)> = Vec::new();
        let mut inner: Vec<Point3> = Vec::new();
        while let Some((by, z)) = open
            .iter()
            .min_by(|a, b| a.1.total_cmp(b.1))
            .map(|(&l, &z)| (l, z))
        {
            super::tick(cx, budget)?;
            open.remove(&by);
            if !done.insert(by) || by.0 == self.face.id() {
                continue;
            }
            let Some(f) = self.b.face(by.0) else { continue };
            let kind = self.kind(f);
            if kind == Kind::Odd {
                plain = false;
                continue;
            }
            if kind != Kind::Tread {
                if kind == Kind::Lid
                    && self.way < 0.
                    && let Some(own) = self.own(f)
                {
                    lids.push((f, own));
                }
                for l in f.loops() {
                    // In at a window only where it cuts, as for a body of planes.
                    if at(l) == by || outer(l) || self.way < 0. {
                        done.insert(at(l));
                        plain &= self.cross(l, z, &mut open);
                    }
                }
                continue;
            }
            let Some(own) = self.own(f) else { continue };
            if z > own + self.zone
                || own >= self.travel - self.zone
                || !self.takes(gap, f, own, cx, budget)?
            {
                continue;
            }
            let (stand, walls) = self.stands(f, own, &round)?;
            let mut to = self.travel;
            if stand == Stand::Stands {
                let Some(deep) = self.hangs(f, own, &round) else {
                    stood = true;
                    continue;
                };
                to = deep;
            }
            round.extend(self.round(walls.into_iter()));
            found.treads.insert(by.0, (own, to));
            let holes = f.loops().filter(|l| !outer(*l)).flat_map(Loop::uses);
            inner.extend(holes.map(|u| u.start().point()));
            for l in f.loops() {
                done.insert(at(l));
                plain &= self.cross(l, own, &mut open);
            }
        }
        lids.sort_by(|a, b| a.1.total_cmp(&b.1));
        for (lid, z) in lids {
            if (stood || self.holds(gap, lid, z, found, cx, budget)?)
                && self.widens(gap, lid, z, cx, budget)?
            {
                // Each stage is strictly shorter than the move it is part of.
                if z <= self.zone || z >= self.travel - self.zone {
                    return Err(self.refused());
                }
                found.roof = Some(found.roof.map_or(z, |a| a.min(z)));
                return Ok(());
            }
        }
        if stood {
            // The sweep's sides may bound what stands only where nothing else can be behind them.
            if !plain || self.way > 0. {
                return Err(self.refused());
            }
            found.spared.extend(gap.uses().map(|u| u.start().point()));
            found.spared.extend(inner);
        }
        Ok(())
    }

    /// Notes the loops across the edges of `l`, each at the height the front, now at `z`, can cross to it.
    /// Whether every edge was read.
    fn cross(&self, l: Loop<'b>, z: f64, open: &mut BTreeMap<At, f64>) -> bool {
        let mut read = true;
        for u in l.uses() {
            let Some([near, _]) = heights(u, self.p, self.out * self.way) else {
                read = false;
                continue;
            };
            let near = near.max(z);
            if near >= self.travel - self.zone {
                continue;
            }
            for l in across(u) {
                let to = open.entry(at(l)).or_insert(near);
                *to = to.min(near);
            }
        }
        read
    }

    /// The region `loops` bound in the plane at `own`.
    fn region(
        &self,
        (f, own): (FaceId, f64),
        uses: impl Iterator<Item = Use<'b>>,
        cx: &mut Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Region, OffsetError> {
        let slide = Affine::translation(self.out * (self.way * own));
        let (there, _) = self
            .frame
            .transformed(&slide)
            .ok_or_else(|| self.refused())?;
        Ok(profile(self.b, f, &pieces(uses), &there, cx, budget)?.region)
    }

    fn shares(
        &self,
        a: &Region,
        b: &[&Region],
        op: RegionOp,
        cx: &mut Cx<'_>,
        budget: &mut Budget,
    ) -> Result<bool, OffsetError> {
        let before = budget.used();
        let res = self.b.resolution();
        let left = scx_planar::boolean(&[a], b, op, res, budget, cx.stop).map_err(|e| match e {
            scx_planar::RegionBooleanError::Stopped => OffsetError::Stopped,
            scx_planar::RegionBooleanError::Exhausted(_) => OffsetError::Exhausted,
            _ => self.refused(),
        })?;
        cx.scratch.note_charged(budget.used() - before);
        Ok(!left.is_empty())
    }

    /// Whether the lid `f` at `own` lies beside the gap in part: the roof of a space wider than it.
    fn widens(
        &self,
        gap: Loop<'b>,
        f: Face<'b>,
        own: f64,
        cx: &mut Cx<'_>,
        budget: &mut Budget,
    ) -> Result<bool, OffsetError> {
        let lid = self.region((f.id(), own), f.uses(), cx, budget)?;
        let room = self.region((self.face.id(), 0.), gap.uses(), cx, budget)?;
        self.shares(&lid, &[&room], RegionOp::Subtract, cx, budget)
    }

    /// Whether a tread that does not go along lies under the lid `f` at `own` before the target, in part
    /// beside the gap: the front would cut it there.
    fn holds(
        &self,
        gap: Loop<'b>,
        f: Face<'b>,
        own: f64,
        found: &Found,
        cx: &mut Cx<'_>,
        budget: &mut Budget,
    ) -> Result<bool, OffsetError> {
        let mut under = Vec::new();
        for g in self.b.faces().filter(|g| self.kind(*g) == Kind::Tread) {
            let Some(z) = self.own(g) else { continue };
            if z > own + self.zone
                && z < self.travel - self.zone
                && !found.treads.contains_key(&g.id())
            {
                under.push((g, z));
            }
        }
        if under.is_empty() {
            return Ok(false);
        }
        let lid = self.region((f.id(), own), f.uses(), cx, budget)?;
        let room = self.region((self.face.id(), 0.), gap.uses(), cx, budget)?;
        for (g, z) in under {
            let tread = self.region((g.id(), z), g.uses(), cx, budget)?;
            if self.shares(&tread, &[&lid], RegionOp::Intersect, cx, budget)?
                && self.shares(&tread, &[&room], RegionOp::Subtract, cx, budget)?
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether the front takes the tread `f` at `own`: it has a part in the gap `gap`, and where the move
    /// adds nothing is over it before the target.
    fn takes(
        &self,
        gap: Loop<'b>,
        f: Face<'b>,
        own: f64,
        cx: &mut Cx<'_>,
        budget: &mut Budget,
    ) -> Result<bool, OffsetError> {
        let tread = self.region((f.id(), own), f.uses(), cx, budget)?;
        let room = self.region((self.face.id(), 0.), gap.uses(), cx, budget)?;
        if !self.shares(&tread, &[&room], RegionOp::Intersect, cx, budget)? {
            return Ok(false);
        }
        if self.shares(&tread, &[&self.outline], RegionOp::Subtract, cx, budget)? {
            return Err(self.refused());
        }
        if self.way < 0. {
            return Ok(true);
        }
        let mut over = Vec::new();
        for g in self.b.faces() {
            match self.kind(g) {
                Kind::Lid => {
                    let Some(z) = self.own(g) else { continue };
                    if z > own + self.zone && z < self.travel - self.zone {
                        over.push(self.region((g.id(), z), g.uses(), cx, budget)?);
                    }
                }
                Kind::Odd if self.near(f, g, own) => return Err(self.refused()),
                _ => {}
            }
        }
        let over: Vec<&Region> = over.iter().collect();
        if over.is_empty() || !self.shares(&tread, &over, RegionOp::Intersect, cx, budget)? {
            return Ok(true);
        }
        // The boss goes on over all of it: the floor of a slot, which stays open. Over a part: not read.
        if self.shares(&tread, &over, RegionOp::Subtract, cx, budget)? {
            return Err(self.refused());
        }
        Ok(false)
    }

    /// Whether the box of `g` comes into the space the tread `f` at `own` sweeps.
    fn near(&self, f: Face<'_>, g: Face<'_>, own: f64) -> bool {
        let (Some(a), Some(b)) = (f.bounding_box(), g.bounding_box()) else {
            return true;
        };
        let by = |z: f64| Affine::translation(self.out * (self.way * z)).transformed_box(a);
        // Clear of the tread itself: a round that runs down from it is not over it.
        let (Some(a), Some(to)) = (by(2. * self.zone), by(self.travel - own)) else {
            return true;
        };
        !Extent3d::union(a, to).are_disjoint(&b, 0.)
    }

    /// The faces `walls` round the gap, and the pieces of each on its own surface that it meets.
    fn round(&self, walls: impl Iterator<Item = Face<'b>>) -> BTreeSet<FaceId> {
        let mut next: Vec<Face<'b>> = walls.collect();
        let mut all = BTreeSet::new();
        let Some(over) = self.b.bounding_box() else {
            return all;
        };
        while let Some(f) = next.pop() {
            if f.id() == self.face.id() || !all.insert(f.id()) {
                continue;
            }
            next.extend(f.uses().flat_map(across).map(Loop::face).filter(|g| {
                scx_surface::same_surface(g.surface(), f.surface(), &over, self.b.resolution())
            }));
        }
        all
    }

    /// What the tread `face` at `own`, with the treads of its plane it meets, is to the gap, and the walls it
    /// drops down. It is told as [`crate::planar::past_ends`] tells it, from the runs of its outline: a ledge
    /// has the drop on one side and fills a wall of the gap from one neighbour wall to the other.
    ///
    /// # Errors
    ///
    /// The refusal where the outline is not read, or a round between two walls is all it fills.
    fn stands(
        &self,
        face: Face<'b>,
        own: f64,
        round: &BTreeSet<FaceId>,
    ) -> Result<(Stand, Vec<Face<'b>>), OffsetError> {
        let (sides, walls) = self.sides(face, own, round)?;
        // The floor of a notch in a wall of the gap: it drops down that wall alone.
        if !walls.is_empty() && walls.iter().all(|w| round.contains(&w.id())) {
            return Ok((Stand::Joins, walls));
        }
        let last = sides.iter().cycle().skip(sides.len().saturating_sub(1));
        let Some(first) = sides
            .iter()
            .zip(last)
            .position(|(s, b)| s.is == Is::Drop && b.is != Is::Drop)
        else {
            // Drops all round, or none.
            let stand = if sides.iter().any(|s| s.is == Is::Drop) {
                Stand::Stands
            } else {
                Stand::Joins
            };
            return Ok((stand, walls));
        };
        let mut runs: Vec<(bool, Vec<Side>)> = Vec::new();
        for &side in sides.iter().cycle().skip(first).take(sides.len()) {
            let drop = side.is == Is::Drop;
            match runs.last_mut() {
                Some((is, run)) if *is == drop => self.lengthen(run, side),
                _ => runs.push((drop, vec![side])),
            }
        }
        let turns: Vec<f64> = runs
            .iter()
            .filter(|r| r.0)
            .map(|r| self.turning(&r.1))
            .collect();
        let turned = turns.iter().any(|&t| t > 0.);
        let parts = turns.iter().filter(|&&t| t >= 0.).count() > 1;
        // The walls of the gap between two other sides in one run.
        let filled: Vec<&Side> = runs
            .iter()
            .filter(|r| !r.0)
            .flat_map(|(_, run)| run.iter().skip(1).take(run.len().saturating_sub(2)))
            .filter(|s| s.is == Is::Wall)
            .collect();
        if turned || parts || filled.is_empty() {
            return Ok((Stand::Stands, walls));
        }
        if filled.iter().all(|s| s.turn != 0.) {
            return Err(self.refused());
        }
        Ok((Stand::Joins, walls))
    }

    /// Adds `s` to `run`, or to its last side where the two run on as one line or one round.
    fn lengthen(&self, run: &mut Vec<Side>, s: Side) {
        let on = |p: &Side| {
            let off = p.to.cross(s.from).length();
            // Of a round, the radius too.
            let bent = |s: &Side| s.turn / s.from.length();
            let alike = (p.turn == 0.) == (s.turn == 0.)
                && (bent(p) - bent(&s)).abs() * p.from.length() * s.from.length() <= self.zone;
            p.is == s.is
                && p.to.dot(s.from) > 0.
                && off <= self.zone * (p.to + s.from).length()
                && alike
        };
        match run.last_mut() {
            Some(p) if on(p) => {
                let long = p.from.length() + s.from.length();
                p.from = p.from * (long / p.from.length());
                p.to = s.to * (long / s.to.length());
                p.turn += s.turn;
            }
            _ => run.push(s),
        }
    }

    /// How far the sides `run` turn to the left from the first to the last, in radians: zero where the last
    /// runs as the first does, within the zone over its length.
    fn turning(&self, run: &[Side]) -> f64 {
        let own: f64 = run.iter().map(|s| s.turn).sum();
        let turn = run
            .iter()
            .zip(run.iter().skip(1))
            .map(|(a, b)| scx_num::fmath::atan2(a.to.cross(b.from).dot(self.out), a.to.dot(b.from)))
            .sum::<f64>()
            + own;
        let short = run
            .first()
            .zip(run.last())
            .map_or(0., |(a, b)| a.from.length().min(b.to.length()));
        if turn.abs() * short <= self.zone {
            0.
        } else {
            turn
        }
    }

    /// The outline of the tread `face` at `own` and the treads it meets in its plane, as one; and the walls
    /// it drops down, those of the holes in it among them.
    fn sides(
        &self,
        face: Face<'b>,
        own: f64,
        round: &BTreeSet<FaceId>,
    ) -> Result<(Vec<Side>, Vec<Face<'b>>), OffsetError> {
        let level = |f: Face<'b>| {
            self.kind(f) == Kind::Tread && self.own(f).is_some_and(|z| (z - own).abs() <= self.zone)
        };
        let mut group = BTreeSet::from([face.id()]);
        let mut next = vec![face];
        let mut from = BTreeMap::new();
        while let Some(f) = next.pop() {
            for u in f.uses() {
                let over = across(u)
                    .next()
                    .map(Loop::face)
                    .ok_or_else(|| self.refused())?;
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
        let mut walls = Vec::new();
        // The loop round the most is the outline; the others are holes in it.
        let mut best: (f64, Vec<Side>) = (0., Vec::new());
        while let Some((start, mut one)) = from.pop_first() {
            let mut ring = vec![one];
            while one.0.end().id() != start {
                one = from
                    .remove(&one.0.end().id())
                    .ok_or_else(|| self.refused())?;
                ring.push(one);
            }
            let mut area = 0.;
            let mut sides = Vec::new();
            for (u, wall) in ring {
                let (mut side, twice) = self.side(u)?;
                area += twice;
                if self.drops(u)? {
                    side.is = Is::Drop;
                    walls.push(wall);
                } else if round.contains(&wall.id()) {
                    side.is = Is::Wall;
                }
                sides.push(side);
            }
            if area.abs() > best.0.abs() {
                best = (area, sides);
            }
        }
        let (area, mut sides) = best;
        if area < 0. {
            sides.reverse();
            for s in &mut sides {
                (s.from, s.to, s.turn) = (-s.to, -s.from, -s.turn);
            }
        }
        Ok((sides, walls))
    }

    /// Whether the wall across `u` falls away from the tread, or rises from it where the move adds.
    fn drops(&self, u: Use<'b>) -> Result<bool, OffsetError> {
        match scx_bodyq::convex_mid(self.b, u.edge().id(), scx_num::math::EFF_ZERO_RAD) {
            Ok(Convexity::Convex) => Ok(self.way < 0.),
            Ok(Convexity::Concave) => Ok(self.way > 0.),
            _ => Err(self.refused()),
        }
    }

    /// The side along `u`, and twice the area it bounds about the face's own point.
    fn side(&self, u: Use<'b>) -> Result<(Side, f64), OffsetError> {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return Err(self.refused());
        };
        let (a, b) = (u.start().point(), u.end().point());
        let chord = (a - self.p).cross(b - self.p).dot(self.out);
        let is = Is::Other;
        match curve {
            Curve::Line(_) => {
                let way = b - a;
                Ok((
                    Side {
                        from: way,
                        to: way,
                        turn: 0.,
                        is,
                    },
                    chord,
                ))
            }
            Curve::Circle(c) => {
                // The way round is the frame's, the circle's own sense and the use's together.
                let about = c.frame().z().as_vec().dot(self.out).signum();
                let run = c.sense().sign() * u.sense().sign();
                let turn = about * run * (interval.max() - interval.min());
                let r = c.radius().mm();
                let tangent = |q: Point3| self.out.cross(q - c.frame().origin()) * turn;
                let side = Side {
                    from: tangent(a),
                    to: tangent(b),
                    turn,
                    is,
                };
                Ok((side, chord + r * r * (turn - scx_num::fmath::sin(turn))))
            }
            _ => Err(self.refused()),
        }
    }

    /// How deep what `face`, a tread at `own` that stands in the gap, belongs to goes, where it hangs on the
    /// walls `round` the gap alone: no other tread is under it, and it ends before the target. It would come
    /// loose, so it goes.
    fn hangs(&self, face: Face<'b>, own: f64, round: &BTreeSet<FaceId>) -> Option<f64> {
        if self.way > 0. {
            return None;
        }
        let mut far = own;
        let mut seen = BTreeSet::from([face.id(), self.face.id()]);
        let mut next = vec![face];
        while let Some(f) = next.pop() {
            for g in f.uses().flat_map(across).map(Loop::face) {
                if round.contains(&g.id()) || !seen.insert(g.id()) {
                    continue;
                }
                for u in g.uses() {
                    far = far.max(heights(u, self.p, -self.out)?[1]);
                }
                let under =
                    self.kind(g) == Kind::Tread && self.own(g).is_none_or(|z| z > own + self.zone);
                if far > self.travel + self.zone || under || self.kind(g) == Kind::Odd {
                    return None;
                }
                next.push(g);
            }
        }
        Some(far.min(self.travel))
    }
}
