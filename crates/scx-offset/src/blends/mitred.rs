// Written for solidcorex. Apache-2.0.
//! Rounds of one radius that meet in mitres, one of them on a curved wall (rows PF9009 and
//! PF9058): the end of a coil or of a bent bar rounded all round.
//!
//! Each round's offset is the ball of the offset radius rolled on the moved walls, and two
//! of them still meet in a mitre. That mitre ends where both rounds touch the wall they share,
//! tangent there to each other as well: the two surfaces cross in two branches through one
//! point. Moved in place each round is a fitted net, a little off the surface it stands for,
//! and two such nets have no crossing there but a near miss, so the mitre has no sure end.
//! The rounds come off together instead, the sharp body is offset, and they are made again in
//! one ask at the offset radius (or left sharp where that is not above zero), which
//! builds the mitre as the first blend did.
//!
//! The pin offsets each round as itself and meets the two
//! (`surface::procedural_blend::offset::procedural_offset`, then `mate_edges`); the volumes of
//! the two agree where both build.
//!
//! Read up front from the faces alone. The group is made again in one ask, at one radius, so its
//! rounds must have that radius each: the same recorded radius, to the last bit, and the same
//! radius once offset, or all of them none. Radii a few steps apart are other rounds, and one
//! size for them would change the shape of some. A group is left to the other routes where they
//! differ, where a round of it runs smoothly into anything at an end (the next round, or a
//! corner's patch, whatever its surface, but the one two of its rounds turn a corner of the face they
//! share with, [`corner_turns`]: closed in a point, it has no offset that is a patch again), or where a round has a reason of its own to move in
//! place ([`super::crosses_crease`], [`super::On::Kin`]).

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_blend::Size as AskSize;
use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, Use};
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::blend::{Section, Size};
use scx_surface::{Definition, Surface};

use super::corner_turns::{self, Stars, Turn};
use super::{
    Carried, On, PIN_TANGENCY_DEG, Route, at_an_angle, creased_along, exact_radius, matched, nets,
    normal_at_middle, rules, stored_on, unsupported,
};
use crate::error::{BlendWhy, OffsetError};
use crate::read_nets::OwnSurfaces;

/// A round as its faces show it.
struct Seen {
    supports: [FaceId; 2],
    radius: Length,
    /// On a stored blend: a round with no closed form.
    stored: bool,
    /// The rounds it meets across its ends, and any other face it runs smoothly into there.
    beside: BTreeSet<FaceId>,
    /// The rounds it meets across a corner's patch ([`corner_turns`]), each with the patch.
    across: BTreeMap<FaceId, FaceId>,
    /// The flat faces beside its ends that it is no round of.
    ends: BTreeSet<FaceId>,
}

/// The asked rounds that come off together and go back mitred (module docs), by face. Every use, fin and
/// link read is paid from `balance`, and what the reads of the surfaces cost too.
///
/// # Errors
///
/// A stop or a spent budget, and what a round's own reads refuse.
pub(super) fn groups(
    body: &Brep,
    own: &OwnSurfaces,
    asked: &BTreeMap<FaceId, Length>,
    stars: &mut Stars,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BTreeMap<FaceId, Carried>, OffsetError> {
    let mut out = BTreeMap::new();
    // perf: a body with no stored round and no torus reads its faces' kinds, and what [`nets::rings`] does.
    let mut any = false;
    let mut turns: BTreeMap<FaceId, Turn> = BTreeMap::new();
    for &f in asked.keys() {
        corner_turns::pay(balance, cx)?;
        let torus = is_torus(body, f);
        any |= torus || is_stored(body, f);
        if torus && let Some(t) = corner_turns::read(body, f, stars, balance, cx)? {
            turns.insert(f, t);
        }
    }
    if !any {
        return nets::rings(body, asked, balance, cx);
    }
    let mut rails = Rails::default();
    let mut seen: BTreeMap<FaceId, Seen> = BTreeMap::new();
    for (&f, &d) in asked {
        if d.mm() != 0.0
            && let Some(s) = read(body, own, f, asked, &mut rails, balance, cx)?
        {
            seen.insert(f, s);
        }
    }
    // Across a patch the two rounds meet as in a mitre.
    for t in turns.values() {
        corner_turns::pay(balance, cx)?;
        let [a, b] = t.rounds;
        if asked.get(&t.face) != asked.get(&a) || !seen.contains_key(&a) || !seen.contains_key(&b) {
            continue;
        }
        for (f, g) in [(a, b), (b, a)] {
            if let Some(s) = seen.get_mut(&f) {
                s.beside.remove(&t.face);
                s.across.insert(g, t.face);
            }
        }
    }
    let mut left: BTreeSet<FaceId> = seen.keys().copied().collect();
    while let Some(first) = left.pop_first() {
        let mut group = vec![first];
        let mut i = 0;
        while let Some((f, s)) = group.get(i).and_then(|f| Some((*f, seen.get(f)?))) {
            for g in s.beside.iter().chain(s.across.keys()) {
                corner_turns::pay(balance, cx)?;
                // (a slot's end wall is a half round between its sides, and the rim's round there rolls on it)
                let rolls = seen.get(g).is_some_and(|o| o.supports.contains(&f));
                if !rolls && left.remove(g) {
                    group.push(*g);
                }
            }
            i += 1;
        }
        if group.len() < 2 {
            continue;
        }
        let mut off = false;
        for f in &group {
            corner_turns::pay(balance, cx)?;
            off |= seen
                .get(f)
                .is_some_and(|s| s.stored || !s.across.is_empty())
                || runs_past(body, *f, &seen, balance, cx)?
                || rings_on_a_curve(body, *f, &seen, balance, cx)?;
        }
        if !off || !mitred(body, &group, (&seen, &mut rails), asked, balance, cx)? {
            continue;
        }
        let Some(route) = one_route(body, &group, asked, balance, cx)? else {
            continue;
        };
        for f in group {
            corner_turns::pay(balance, cx)?;
            let Some(s) = seen.get(&f) else { continue };
            for t in s.across.values().filter_map(|t| turns.get(t)) {
                out.insert(t.face, t.carried(AskSize::Radius(s.radius)));
            }
            out.insert(
                f,
                Carried {
                    face: f,
                    supports: s.supports,
                    size: AskSize::Radius(s.radius),
                    section: Section::Circle,
                    route,
                    linked: true,
                    picked: false,
                    stretches: None,
                },
            );
        }
    }
    for (f, c) in nets::rings(body, asked, balance, cx)? {
        corner_turns::pay(balance, cx)?;
        out.entry(f).or_insert(c);
    }
    Ok(out)
}

/// The uses of a face by the faces across them, a face walked once.
#[derive(Default)]
struct Rails<'b>(BTreeMap<FaceId, BTreeMap<FaceId, Vec<Use<'b>>>>);

impl<'b> Rails<'b> {
    /// The uses of `on` whose edges `other` shares, in the order `on` has them.
    ///
    /// # Errors
    ///
    /// A stop or a spent budget: a unit for each fin of `on`, once.
    fn of(
        &mut self,
        on: Face<'b>,
        other: FaceId,
        balance: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<&[Use<'b>], OffsetError> {
        let by = match self.0.entry(on.id()) {
            Entry::Occupied(by) => by.into_mut(),
            Entry::Vacant(none) => {
                let mut by: BTreeMap<FaceId, Vec<Use<'b>>> = BTreeMap::new();
                for u in on.uses() {
                    for n in u.edge().fins() {
                        corner_turns::pay(balance, cx)?;
                        by.entry(n.face).or_default().push(u);
                    }
                }
                none.insert(by)
            }
        };
        Ok(by.get(&other).map_or(&[], Vec::as_slice))
    }

    /// [`super::crosses_crease`] of the round `f` on `g`.
    ///
    /// # Errors
    ///
    /// [`Self::of`]'s.
    fn creased(
        &mut self,
        body: &'b Brep,
        [f, g]: [FaceId; 2],
        balance: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<bool, OffsetError> {
        let net = |w: &Face<'_>| matches!(w.surface(), Surface::Nurbs(_));
        let Some(wall) = body.face(g).filter(net) else {
            return Ok(false);
        };
        let rails = self.of(wall, f, balance, cx)?;
        Ok(creased_along(wall, rails.iter().copied()))
    }

    /// The normals of `f` and `g` at the middle of each edge they share, each read on its own use
    /// ([`super::rail_normal`]). A seam of the one may cut their edge in two, and the two have their
    /// uses in any order, so a pair is of one edge.
    ///
    /// # Errors
    ///
    /// [`Self::of`]'s, with a unit for each use; [`BlendWhy::NoSection`] where they share no edge or
    /// one has no normal there.
    fn normals(
        &mut self,
        body: &'b Brep,
        [f, g]: [FaceId; 2],
        balance: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Vec<[Vec3; 2]>, OffsetError> {
        let none = |on: FaceId| move || unsupported(on, BlendWhy::NoSection);
        let mut read = |on: FaceId, other: FaceId| {
            let face = body.face(on).ok_or_else(none(on))?;
            let mut at: BTreeMap<EdgeId, Vec3> = BTreeMap::new();
            for u in self.of(face, other, balance, cx)?.to_vec() {
                corner_turns::pay(balance, cx)?;
                at.insert(
                    u.edge().id(),
                    normal_at_middle(face, u).ok_or_else(none(on))?,
                );
            }
            if at.is_empty() {
                Err(none(on)())
            } else {
                Ok(at)
            }
        };
        let (of_f, of_g) = (read(f, g)?, read(g, f)?);
        of_f.iter()
            .map(|(e, m)| Ok([*m, *of_g.get(e).ok_or_else(none(g))?]))
            .collect()
    }

    /// Whether `f` and `g` meet at an angle in the middle of every edge they share: the cosine of their
    /// normals there is under `along`. A round around a wall in two halves is two pieces that share two
    /// edges.
    ///
    /// # Errors
    ///
    /// [`Self::normals`]'s.
    fn apart(
        &mut self,
        body: &'b Brep,
        faces: [FaceId; 2],
        along: f64,
        balance: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<bool, OffsetError> {
        let normals = self.normals(body, faces, balance, cx)?;
        Ok(normals.iter().all(|[m, n]| m.dot(*n).abs() < along))
    }
}

fn is_torus(body: &Brep, f: FaceId) -> bool {
    let surface = body.face(f).map(Face::surface);
    matches!(surface, Some(Surface::Torus(_)))
}

/// Whether `f` lies on a stored circular blend of one radius.
fn is_stored(body: &Brep, f: FaceId) -> bool {
    matches!(
        body.face(f).map(Face::surface),
        Some(Surface::Procedural(p)) if matches!(
            p.definition(),
            Definition::Blend(b) if b.base().blend().two_sided()
                && b.base().blend().section() == Section::Circle
                && matches!(b.base().blend().size(), Size::Constant(_))
        )
    )
}

/// The round `f`, both its supports asked at its own distance; `None` for any other face.
fn read<'b>(
    body: &'b Brep,
    own: &OwnSurfaces,
    f: FaceId,
    asked: &BTreeMap<FaceId, Length>,
    rails: &mut Rails<'b>,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Seen>, OffsetError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let (supports, radius, on_blend) = match face.surface() {
        Surface::Procedural(p) => {
            let (Definition::Blend(b), true) = (p.definition(), is_stored(body, f)) else {
                return Ok(None);
            };
            let Some(walls) = matched(body, own, f, b)? else {
                return Ok(None);
            };
            for (g, on) in walls {
                if on == On::Kin || rails.creased(body, [f, g], balance, cx)? {
                    return Ok(None);
                }
            }
            let Some((supports, AskSize::Radius(r), _)) = stored_on(f, b, walls.map(|(g, _)| g))?
            else {
                return Ok(None);
            };
            (supports, r, true)
        }
        Surface::Cylinder(_) | Surface::Torus(_) => {
            let mut sides: BTreeSet<FaceId> = BTreeSet::new();
            for u in face.uses() {
                corner_turns::pay(balance, cx)?;
                if rules(face.surface(), u.edge().shape()) {
                    for g in u.edge().fins().map(|n| n.face).filter(|&g| g != f) {
                        corner_turns::pay(balance, cx)?;
                        sides.insert(g);
                    }
                }
            }
            let mut two = sides.into_iter();
            let (Some(a), Some(b), None) = (two.next(), two.next(), two.next()) else {
                return Ok(None);
            };
            for g in [a, b] {
                // Tangent to each side along its contact, or it is a wall and no round.
                let normals = rails.normals(body, [f, g], balance, cx)?;
                if normals.into_iter().any(at_an_angle)
                    || rails.creased(body, [f, g], balance, cx)?
                {
                    return Ok(None);
                }
            }
            let r = match face.surface() {
                Surface::Cylinder(c) => c.radius(),
                Surface::Torus(t) => t.minor(),
                _ => return Ok(None),
            };
            ([a, b], r, false)
        }
        _ => return Ok(None),
    };
    let own = asked.get(&f).map(|d| d.mm());
    if supports.iter().any(|g| asked.get(g).map(|d| d.mm()) != own) {
        return Ok(None);
    }
    let mut beside = BTreeSet::new();
    let mut ends = BTreeSet::new();
    for u in face.uses() {
        for g in u.edge().fins().map(|n| n.face) {
            corner_turns::pay(balance, cx)?;
            if g != f && !supports.contains(&g) && !beside.contains(&g) {
                if roundish(body, g) || runs_into(body, u.edge(), [f, g], balance, cx)? {
                    beside.insert(g);
                } else {
                    ends.insert(g);
                }
            }
        }
    }
    Ok(Some(Seen {
        supports,
        radius,
        stored: on_blend,
        beside,
        across: BTreeMap::new(),
        ends,
    }))
}

/// Whether `g` may be a round or a corner's patch, by its surface's kind.
pub(super) fn roundish(body: &Brep, g: FaceId) -> bool {
    body.face(g).is_some_and(|n| match n.surface() {
        Surface::Cylinder(_) | Surface::Torus(_) | Surface::Sphere(_) => true,
        Surface::Procedural(p) => matches!(p.definition(), Definition::Blend(_)),
        _ => false,
    })
}

/// Whether the two faces run smoothly into each other across `edge`: their normals within the
/// pin's tangency of parallel at one of three places along it. Yes too where they cannot be
/// read, as the group is then not known to end there. A no excludes a smooth run at those three
/// places alone; it certifies nothing between them. The feet are paid from `balance`.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`], which say nothing of the faces.
fn runs_into(
    body: &Brep,
    edge: Edge<'_>,
    faces: [FaceId; 2],
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(true);
    };
    for t in [0.25, 0.5, 0.75] {
        let p = curve.point(interval.min() + t * interval.length());
        let stop = cx.stop;
        let before = balance.used();
        let mut normal = |f: FaceId| -> Result<Option<Vec3>, OffsetError> {
            let Some(surface) = body.face(f).map(Face::surface) else {
                return Ok(None);
            };
            match surface.invert(p, None, None, &mut *balance, stop) {
                Ok(foot) => Ok(surface
                    .normal(foot.foot().at, [Approach::Above; 2])
                    .map(scx_num::math::UnitVec3::as_vec)),
                Err(e) => match e.kind() {
                    ErrorKind::Cancelled => Err(OffsetError::Stopped),
                    ErrorKind::Exhausted => Err(OffsetError::Exhausted),
                    _ => Ok(None),
                },
            }
        };
        let [a, b] = faces;
        let (a, b) = (normal(a), normal(b));
        cx.scratch
            .note_charged(balance.used().saturating_sub(before));
        let (Some(a), Some(b)) = (a?, b?) else {
            return Ok(true);
        };
        if !at_an_angle([a, b]) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// How every round of `group` goes back: at the one radius they all have once offset, each by its
/// own distance, or not at all where they all collapse. `None` where two of them differ in any
/// bit, or where one has no radius to read: the other routes judge that round.
///
/// # Errors
///
/// A stop or a spent budget on the way, which is no word on the round.
fn one_route(
    body: &Brep,
    group: &[FaceId],
    asked: &BTreeMap<FaceId, Length>,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Route>, OffsetError> {
    let mut one = None;
    for f in group {
        let Some(&d) = asked.get(f) else {
            return Ok(None);
        };
        corner_turns::pay(balance, cx)?;
        let made = match cx.metered(&mut *balance, |cx| exact_radius(body, *f, d, cx)) {
            Ok(r) => Route::Exact(r),
            Err(e) if matches!(e.kind(), ErrorKind::Cancelled | ErrorKind::Exhausted) => {
                return Err(e);
            }
            Err(_) => return Ok(None),
        };
        if one.is_some_and(|o| o != made) {
            return Ok(None);
        }
        one = Some(made);
    }
    Ok(one)
}

/// Whether `f` runs on past the edge it turns at, over a face the round it meets there rolls on, one of
/// the two a torus: their offsets touch where both leave the face they share, a point their meet
/// has no direction at (a slot's wall and floor rounded against a ball).
fn runs_past(
    body: &Brep,
    f: FaceId,
    seen: &BTreeMap<FaceId, Seen>,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let Some(s) = seen.get(&f) else {
        return Ok(false);
    };
    for g in &s.beside {
        corner_turns::pay(balance, cx)?;
        let over = |o: &Seen| o.supports.iter().any(|x| s.ends.contains(x));
        if (is_torus(body, f) || is_torus(body, *g)) && seen.get(g).is_some_and(over) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the ring `f` meets another ring in a mitre on a curved wall both roll on (rounds between a
/// ball and the flat walls of a duct, issue 2830). Moved in place the two offsets still touch in the
/// mitre's end on that wall, where their meet has two branches and no direction.
fn rings_on_a_curve(
    body: &Brep,
    f: FaceId,
    seen: &BTreeMap<FaceId, Seen>,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let Some(s) = seen.get(&f).filter(|_| is_torus(body, f)) else {
        return Ok(false);
    };
    let flat = |g: FaceId| matches!(body.face(g).map(Face::surface), Some(Surface::Plane(_)));
    for g in &s.beside {
        corner_turns::pay(balance, cx)?;
        let Some(o) = seen.get(g).filter(|_| is_torus(body, *g)) else {
            continue;
        };
        let mut both = s.supports.iter().filter(|x| o.supports.contains(x));
        if one_shared(s, o) && both.any(|x| !flat(*x)) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether two rounds roll on one face in common.
fn one_shared(a: &Seen, b: &Seen) -> bool {
    a.supports.iter().filter(|x| b.supports.contains(x)).count() == 1
}

/// Whether the rounds of `group` are of one recorded radius and one distance and meet each other
/// in mitres alone: across an edge between two rounds with one support in common, at an angle. A
/// round may be in pieces between its two walls, and may end against a wall of the next one.
fn mitred<'b>(
    body: &'b Brep,
    group: &[FaceId],
    (seen, rails): (&BTreeMap<FaceId, Seen>, &mut Rails<'b>),
    asked: &BTreeMap<FaceId, Length>,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let along = fmath::cos(PIN_TANGENCY_DEG.to_radians());
    let one = |f: &FaceId| Some((seen.get(f)?.radius.mm(), asked.get(f)?.mm()));
    let first = group.first().and_then(one);
    // With a corner's patch among them the rounds have no place of their own to move to, so one that
    // runs smoothly into the next (round a slot's end) comes off too.
    let turned = group
        .iter()
        .any(|f| seen.get(f).is_some_and(|s| !s.across.is_empty()));
    let mut walls: BTreeSet<FaceId> = BTreeSet::new();
    for f in group {
        corner_turns::pay(balance, cx)?;
        walls.extend(seen.get(f).into_iter().flat_map(|s| s.supports));
    }
    for f in group {
        let Some(s) = seen.get(f) else {
            return Ok(false);
        };
        if first.is_none() || one(f) != first {
            return Ok(false);
        }
        for g in s.across.keys() {
            if !seen.get(g).is_some_and(|o| one_shared(s, o)) {
                return Ok(false);
            }
        }
        for g in &s.beside {
            let Some(o) = seen.get(g) else {
                // a wall the next round rolls on, that this one ends against at an angle: the side of
                // a lower post beside the round on its top
                if walls.contains(g) && rails.apart(body, [*f, *g], along, balance, cx)? {
                    continue;
                }
                return Ok(false);
            };
            // two pieces of one round, over a division of its wall
            if s.stored && o.stored && s.supports.iter().all(|x| o.supports.contains(x)) {
                continue;
            }
            if !one_shared(s, o) {
                return Ok(false);
            }
            if !turned && !rails.apart(body, [*f, *g], along, balance, cx)? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_blend::BlendAsk;
    use scx_brep::op::{Proofs, Scratch, Settings};
    use scx_brep::{Document, EdgeId};
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    use super::*;

    fn with_cx<T>(run: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let trace = scx_brep::op::NoTrace;
        run(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &trace))
    }

    /// A bar 6 wide and 6 deep, 40 long, bent aside by 4 at its middle: two of its walls flat and
    /// two bent, as the bar swept along a spline has (`scx-paths` `ended_sweep_shell`).
    fn bar(cx: &mut Cx<'_>) -> Brep {
        let bent = |x: f64, [y0, y1, y2, y3]: [f64; 4]| {
            let aside = x + 16.0 / 3.0;
            Segment::Cubic {
                start: Point2::new(x, y0),
                c1: Point2::new(aside, y1),
                c2: Point2::new(aside, y2),
                end: Point2::new(x, y3),
            }
        };
        let up = [0.0, 40.0 / 3.0, 80.0 / 3.0, 40.0];
        let down = [40.0, 80.0 / 3.0, 40.0 / 3.0, 0.0];
        let outline = vec![
            Segment::line(Point2::new(-3.0, 0.0), Point2::new(3.0, 0.0)),
            bent(3.0, up),
            Segment::line(Point2::new(3.0, 40.0), Point2::new(-3.0, 40.0)),
            bent(-3.0, down),
        ];
        let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(6.0));
        let made = scx_make::extrude(&region, &Frame::WORLD, span, cx);
        made.unwrap().body
    }

    /// The edges round the bar's far end, in the order the end has them.
    fn far(b: &Brep) -> Vec<EdgeId> {
        let ends = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)));
        let mut ends = ends.filter(|f| f.uses().all(|u| u.edge().start().point().y > 39.0));
        let cap = ends.next().unwrap();
        cap.uses().map(|u| u.edge().id()).collect()
    }

    fn round(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
        BlendAsk {
            edges,
            size: AskSize::Radius(Length::from_mm(r)),
            section: Section::Circle,
        }
    }

    /// The faces [`groups`] takes when the whole body is offset by `d`, with the radius each is
    /// made again at.
    fn taken(b: &Brep, d: f64, cx: &mut Cx<'_>) -> Vec<Option<f64>> {
        let asked = b.faces().map(|f| (f.id(), Length::from_mm(d))).collect();
        let (own, mut balance) = (OwnSurfaces::new(), Budget::unlimited());
        let made = groups(b, &own, &asked, &mut Stars::default(), &mut balance, cx).unwrap();
        made.values()
            .map(|c| match c.route {
                Route::Exact(r) => r.map(Length::mm),
                other => panic!("{other:?}"),
            })
            .collect()
    }

    /// One size goes on a whole group, so rounds whose radii are steps apart are no group: at a
    /// wall of 0.3 the four below would all have been made 1.200009, one of them 1.8e-5 off its
    /// own, and at 1.5 all left sharp. The first edge is each of the four in turn, so no order
    /// hides it. Four of one radius are taken, at their own radius less the wall.
    #[test]
    fn rounds_of_radii_steps_apart_are_no_group() {
        with_cx(|cx| {
            let b = bar(cx);
            let edges = far(&b);
            assert_eq!(edges.len(), 4);
            let sizes = [
                [1.5, 1.500_009, 1.5, 1.499_991],
                [1.500_009, 1.5, 1.500_009, 1.5],
                [1.5, 1.5, 1.5, 1.5_f64.next_up()],
            ];
            for radii in sizes {
                for first in 0..4 {
                    let asks: Vec<BlendAsk> = (0..4)
                        .map(|i| round(vec![edges[(first + i) % 4]], radii[i]))
                        .collect();
                    let made = scx_blend::blend(&b, &asks, cx).unwrap().done.body;
                    assert_eq!(made.faces().len(), 10);
                    for d in [-0.3, -1.5] {
                        let got = taken(&made, d, cx);
                        assert!(got.is_empty(), "{radii:?} from {first}, {d}: {got:?}");
                    }
                }
            }
            let asks: Vec<BlendAsk> = edges.iter().map(|&e| round(vec![e], 1.5)).collect();
            let made = scx_blend::blend(&b, &asks, cx).unwrap().done.body;
            assert_eq!(taken(&made, -0.3, cx), [Some(1.5 - 0.3); 4]);
            assert_eq!(taken(&made, -1.5, cx), [None; 4]);
        });
    }

    /// One of the bar's long edges rounded as well: at its corner the four rounds of the end run
    /// smoothly into a ball, and into the same ball written as a net, so three mitres are all they
    /// have. Known by its kind alone, the net was no neighbour and the four were taken.
    #[test]
    fn rounds_that_run_into_a_corners_patch_are_no_group() {
        with_cx(|cx| {
            let b = bar(cx);
            let mut edges = far(&b);
            let corner = b.edge(edges[0]).unwrap().start().id();
            let mut there = b.vertex(corner).unwrap().edges().map(Edge::id);
            edges.push(there.find(|e| !edges.contains(e)).unwrap());
            let made = scx_blend::blend(&b, &[round(edges, 1.5)], cx).unwrap();
            let made = made.done.body;
            let ball = |f: &Face<'_>| matches!(f.surface(), Surface::Sphere(_));
            let balls: Vec<FaceId> = made.faces().filter(ball).map(Face::id).collect();
            assert_eq!((made.faces().len(), balls.len()), (12, 1));
            let net = scx_bodyq::nurbs_twin_of(&made, &balls).unwrap().body;
            assert!(!net.faces().any(|f| ball(&f)), "the ball is a net");
            for body in [&made, &net] {
                let got = taken(body, -0.3, cx);
                assert!(got.is_empty(), "{got:?}");
            }
        });
    }
}
