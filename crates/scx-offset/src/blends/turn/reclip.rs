// Written for solidcorex. Apache-2.0.
//! A bevel on a circular edge clipped by a flat runs out on that flat, or, where its small circle
//! passes inside the flat, stops on a triangle square to it. Which of the two is known before
//! anything is cut: the wall and the cone stand still, so the circle's radius at the moved cap and
//! the flat's distance from the axis there are read off the request ([`Recut::plan`]). Where a stop
//! is lost or gained the bevel comes off, the stock is moved, and the same cone is cut again, with
//! the round on the other side of the cap put back after it. Every other edit keeps its route.
use super::super::{BlendWhy, Moves, Picks, Route, found, unsupported};
use super::{
    AskSize, Brep, Carried, Cx, Done, FaceId, Length, OffsetError, OwnSurfaces, Section, Surface,
    Turn,
};
use crate::thin::outward_plane;
use scx_brep::{EdgeShape, EntityChanges, Face, Origin, Tracked};
use scx_curve::{Circle, Curve};
use scx_local::Moved;
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::expansion::{Expansion, difference3, dot3, vec3};
use scx_num::vector3d::{Point3, Vec3};
use std::collections::{BTreeMap, BTreeSet};

/// How far two stored unit directions may part and still be one: the rounding of a turn.
const EPS: f64 = 128. * f64::EPSILON;

/// Pays for `work` reads before they are made, and polls the caller's stop.
fn pay(budget: &mut Budget, cx: &mut Cx<'_>, work: usize) -> Result<(), OffsetError> {
    cx.stop.check().map_err(|_| OffsetError::Stopped)?;
    let work = u64::try_from(work).unwrap_or(u64::MAX);
    cx.scratch.note_charged(work);
    budget.charge(work).map_err(|_| OffsetError::Exhausted)
}

/// `n · (q - p)`, summed exactly and then rounded to within a few last places. A stored plane's origin may lie anywhere along it, so the terms
/// can be far longer than their sum.
fn height(p: Point3, n: Vec3, q: Point3) -> f64 {
    dot3(&difference3(q, p), &vec3(n)).quotient(&Expansion::of(1.))
}

/// A bevel of equal setbacks between a flat cap and a cylinder, clipped by a flat at each end.
struct Land<'a> {
    face: FaceId,
    cap: FaceId,
    wall: FaceId,
    /// The small circle, on the cap.
    near: &'a Circle,
    /// The cap's outward normal.
    axis: Vec3,
    /// The setback.
    width: f64,
    /// The clipping flat of each end, with the triangle the bevel stops on.
    ends: [(FaceId, Option<FaceId>); 2],
}

/// How a bevel ends at a clipping flat.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum End {
    /// The flat cuts the small circle.
    Through,
    /// The small circle meets the flat in one point, to the body's zone: no stop is made.
    Touching,
    /// The small circle passes inside the flat: the bevel stops on a triangle.
    Stopped,
}

impl End {
    /// The end of a bevel whose small circle, of `radius` about `center`, lies in the plane square
    /// to `axis`, once its cap has gone out by `lift` and the clipping flat through `p` with
    /// outward normal `n` by `out`. The cone stands still, so the circle shrinks by the lift. The
    /// distance is that of the line the flat cuts in the moved cap: a leaning flat is read at the
    /// cap's own height. `None` where the flat is parallel to the cap, or leaves the axis no room.
    ///
    /// `p` may lie anywhere on the flat, and a move of a few zones added to a far one is lost. So
    /// the moves are added to the flat's height over the old centre, and nothing is rounded before
    /// the circle is taken off it.
    fn at(
        (p, n, out): (Point3, Vec3, f64),
        (center, axis, radius): (Point3, Vec3, f64),
        lift: f64,
        zone: f64,
    ) -> Option<Self> {
        let sine = n.cross(axis).length();
        if sine <= EPS {
            return None;
        }
        let sine = Expansion::of(sine);
        let n = vec3(n);
        let climb = Expansion::of(lift).mul(&dot3(&vec3(axis), &n));
        let room = dot3(&difference3(p, center), &n)
            .add(&Expansion::of(out))
            .sub(&climb);
        let past = room.sub(&Expansion::difference(radius, lift).mul(&sine));
        let past = past.quotient(&sine);
        (room.quotient(&sine) > zone).then(|| {
            if past.abs() <= zone {
                Self::Touching
            } else if past > 0. {
                Self::Stopped
            } else {
                Self::Through
            }
        })
    }
}

fn across<'a>(body: &'a Brep, edge: scx_brep::Edge<'a>, id: FaceId) -> Option<Face<'a>> {
    if edge.fins().len() != 2 {
        return None;
    }
    body.face(edge.fins().find(|f| f.face != id)?.face)
}

fn triangle(face: Face<'_>) -> bool {
    face.loops().len() == 1
        && face.loops().next().is_some_and(|l| l.len() == 3)
        && face.uses().all(|u| {
            matches!(
                u.edge().shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        })
}

// An end stop is radial and square to the clipping plane. Never
// absorb a triangle just because it has an edge on the cone.
fn stop(body: &Brep, face: Face<'_>, tip: Face<'_>, cap: FaceId) -> Option<FaceId> {
    if !triangle(tip) {
        return None;
    }
    let Surface::Cone(cone) = face.surface() else {
        return None;
    };
    let (p, v) = outward_plane(tip)?;
    // Test the plane on the finite triangle. A normal computed
    // from the difference of two close world points is a poor
    // angular witness for a small stop far from the origin.
    let zone = body.resolution().zone().mm();
    let axis = cone.frame().z().as_vec();
    let origin = cone.frame().origin();
    if height(p, v, origin).abs() > zone {
        return None;
    }
    let mut side = None;
    let mut foot = false;
    for u in tip.uses() {
        let next = across(body, u.edge(), tip.id())?;
        if next.id() == face.id() {
            continue;
        }
        if next.id() == cap {
            foot = true;
            continue;
        }
        let (_, n) = outward_plane(next)?;
        let radial = axis.cross(n).normalized()?.as_vec();
        if tip
            .uses()
            .any(|e| (e.start().point() - origin).dot(radial).abs() > zone)
            || side.replace(next.id()).is_some()
        {
            return None;
        }
    }
    foot.then_some(side?)
}

/// `face` read as such a bevel.
fn recognize<'a>(body: &'a Brep, face: Face<'a>) -> Option<Land<'a>> {
    let Surface::Cone(cone) = face.surface() else {
        return None;
    };
    if (cone.slope().abs() - 1.).abs() > EPS
        || face.loops().len() != 1
        || !(4..=6).contains(&face.loops().next()?.len())
    {
        return None;
    }
    let mut cap = None;
    let mut wall = None;
    let mut ends = Vec::new();
    for u in face.uses() {
        let edge = u.edge();
        let other = across(body, edge, face.id())?;
        if let EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } = edge.shape()
        {
            if edge.start().id() == edge.end().id()
                || c.frame()
                    .z()
                    .as_vec()
                    .cross(cone.frame().z().as_vec())
                    .length()
                    > EPS
            {
                return None;
            }
            match other.surface() {
                Surface::Plane(_) if cap.is_none() => cap = Some((other, c)),
                Surface::Cylinder(_) if wall.is_none() => wall = Some((other, c)),
                _ => return None,
            }
        } else {
            outward_plane(other)?;
            ends.push((
                other,
                matches!(
                    edge.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                ),
            ));
        }
    }
    let (cap, near) = cap?;
    let (wall, far) = wall?;
    let mut tips = Vec::new();
    let mut sides = Vec::new();
    for (other, line) in ends {
        if line {
            tips.push((other.id(), stop(body, face, other, cap.id())?));
        } else {
            sides.push(other.id());
        }
    }
    let [first, second] = sides.as_slice() else {
        return None;
    };
    if first == second || tips.len() > 2 || tips.iter().any(|(_, s)| !sides.contains(s)) {
        return None;
    }
    let tip = |side| {
        let mut own = tips.iter().filter(|t| t.1 == side).map(|t| t.0);
        let tip = own.next();
        own.next().is_none().then_some((side, tip))
    };
    let (_, axis) = outward_plane(cap)?;
    let width = height(far.frame().origin(), axis, near.frame().origin());
    let zone = body.resolution().zone().mm();
    if cone.radius().mm() <= zone
        || axis.cross(cone.frame().z().as_vec()).length() > EPS
        || width <= zone
        || (far.radius().mm() - near.radius().mm() - width).abs() > zone
    {
        return None;
    }
    Some(Land {
        face: face.id(),
        cap: cap.id(),
        wall: wall.id(),
        near,
        axis,
        width,
        ends: [tip(*first)?, tip(*second)?],
    })
}

impl Land<'_> {
    /// Whether the faces of `by`, each going out by its distance, change how an end of the bevel is
    /// made. `None` where the bevel or its wall moves too, or is not left as such a bevel: those
    /// are other edits.
    fn changes(&self, body: &Brep, by: &BTreeMap<FaceId, f64>) -> Option<bool> {
        let zone = body.resolution().zone().mm();
        let out = |id| by.get(&id).copied().unwrap_or(0.);
        let picked = |id| by.contains_key(&id);
        if picked(self.face)
            || picked(self.wall)
            || self.ends.iter().any(|e| e.1.is_some_and(picked))
        {
            return None;
        }
        let lift = out(self.cap);
        let center = self.near.frame().origin();
        let radius = self.near.radius().mm();
        if radius - lift <= zone || self.width + lift <= zone {
            return None;
        }
        let mut changed = false;
        for (side, tip) in self.ends {
            let (p, n) = outward_plane(body.face(side)?)?;
            let circle = (center, self.axis, radius);
            let was = End::at((p, n, 0.), circle, 0., zone)?;
            if (was == End::Stopped) != tip.is_some() {
                return None;
            }
            changed |= was != End::at((p, n, out(side)), circle, lift, zone)?;
        }
        Some(changed)
    }
}

/// Whether the faces `a` and `b` share an edge.
fn beside(
    body: &Brep,
    [a, b]: [FaceId; 2],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    for u in body.face(a).iter().flat_map(|a| a.uses()) {
        pay(budget, cx, 1)?;
        if u.edge().fins().any(|f| f.face == b) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The one cone beside the planes `faces`. `None` where there is none or a second, or one of
/// `faces` is no plane between solid and void. Every side of every face is paid for as it is read.
fn cone_beside(
    body: &Brep,
    faces: &[FaceId],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<FaceId>, OffsetError> {
    let mut cone = None;
    for &id in faces {
        pay(budget, cx, 1)?;
        let Some(face) = body.face(id).filter(|&f| outward_plane(f).is_some()) else {
            return Ok(None);
        };
        for u in face.uses() {
            pay(budget, cx, 1)?;
            if let Some(other) = across(body, u.edge(), id)
                && matches!(other.surface(), Surface::Cone(_))
                && cone.replace(other.id()).is_some_and(|c| c != other.id())
            {
                return Ok(None);
            }
        }
    }
    Ok(cone)
}

/// Reads the record `faces` once, paying for each entry: `each` gets every face that went
/// somewhere other than to itself alone, as [`EntityChanges::kept`] tells it.
fn gone_on(
    faces: &EntityChanges<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    mut each: impl FnMut(Origin),
) -> Result<(), OffsetError> {
    for m in &faces.merged {
        pay(budget, cx, 1 + m.absorbed.len() + m.taken.len())?;
        m.absorbed.iter().for_each(|a| each(a.origin()));
        let own = m.survivor.origin();
        m.taken.iter().filter(|&&o| o != own).for_each(|&o| each(o));
    }
    for &id in &faces.removed {
        pay(budget, cx, 1)?;
        each(id.origin());
    }
    for s in &faces.split {
        pay(budget, cx, 1 + s.pieces.len())?;
        if s.pieces.iter().any(|&p| p != s.from) {
            each(s.from.origin());
        }
    }
    for (made, from) in &faces.created {
        pay(budget, cx, 1 + from.as_slice().len())?;
        let own = made.origin();
        from.iter().filter(|&&o| o != own).for_each(|&o| each(o));
    }
    Ok(())
}

/// An edit that changes how a clipped bevel ends, with what comes off for it.
pub(crate) struct Recut {
    face: FaceId,
    cap: FaceId,
    wall: FaceId,
    tips: Vec<FaceId>,
    /// The round on the other side of the cap, put back after the bevel.
    round: Vec<Carried>,
}

impl Recut {
    /// The recut the move of `faces` by the distances `levels` needs, read on the unchanged body
    /// before anything is built. `turn` is the blends the move takes off. `None` where no end of a
    /// bevel changes, or where the cap carries more than one round, or another bevel.
    pub(crate) fn plan(
        body: &Brep,
        faces: &[FaceId],
        turn: Option<&Turn>,
        levels: impl FnOnce(
            &mut Budget,
            &mut Cx<'_>,
        ) -> Result<Option<Vec<(FaceId, Length)>>, OffsetError>,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Self>, OffsetError> {
        if turn.is_some_and(|t| t.corner.is_some()) {
            return Ok(None);
        }
        // One balance for all that is read here, whatever comes of it.
        let mut budget = cx.budget();
        let Some(cone) = cone_beside(body, faces, &mut budget, cx)?.and_then(|c| body.face(c))
        else {
            return Ok(None);
        };
        // at most six sides, each with a stop of three
        pay(&mut budget, cx, 24)?;
        let Some(land) = recognize(body, cone) else {
            return Ok(None);
        };
        // Where the two flats share an edge the small circle can pass their corner and part
        // before it touches either: the section of the whole taper decides which arcs stay.
        if beside(body, land.ends.map(|e| e.0), &mut budget, cx)? {
            return Ok(None);
        }
        pay(&mut budget, cx, faces.len())?;
        let Some(by) = levels(&mut budget, cx)? else {
            return Ok(None);
        };
        let by = by.into_iter().map(|(f, d)| (f, d.mm())).collect();
        if land.changes(body, &by) != Some(true) {
            return Ok(None);
        }
        // A side that moves along the round need not take it off: it is read on the cap.
        let read;
        let round = match turn {
            Some(turn) => turn.carried.as_slice(),
            None if by.contains_key(&land.cap) => &[],
            None => {
                let before = cx.scratch.overruns();
                let found = cx.metered(&mut budget, |cx| {
                    found(
                        body,
                        &OwnSurfaces::new(),
                        &[(land.cap, Length::ZERO)],
                        Moves::Turned,
                        (Picks::Not, &BTreeSet::new()),
                        cx,
                    )
                });
                // A reading cut short is no answer about the body, whatever it says.
                if cx.scratch.overruns() > before || budget.used() > budget.limit() {
                    return Err(OffsetError::Exhausted);
                }
                read = match found {
                    Ok(round) => round,
                    Err(e) if matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported) => {
                        return Ok(None);
                    }
                    Err(e) => return Err(e),
                };
                read.as_slice()
            }
        };
        let carries = match round {
            [] => true,
            [round] => {
                round.section == Section::Circle
                    && matches!(round.size, AskSize::Radius(_))
                    && round.supports.contains(&land.cap)
                    && !round.supports.contains(&land.wall)
            }
            _ => false,
        };
        Ok(carries.then(|| Self {
            face: land.face,
            cap: land.cap,
            wall: land.wall,
            tips: land.ends.iter().filter_map(|e| e.1).collect(),
            round: round.to_vec(),
        }))
    }

    /// The edit: the bevel, its stops and the round off `body`, `step` on what is left, and both
    /// cut again on it. A refusal on the way is the answer.
    pub(crate) fn build(
        self,
        body: &Brep,
        faces: &[FaceId],
        cx: &mut Cx<'_>,
        step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Done<Moved>, OffsetError>,
    ) -> Result<Done<Moved>, OffsetError> {
        let land = self;
        let carried = land.round.as_slice();
        let mut budget = cx.budget();
        let bad = || unsupported(land.face, BlendWhy::Supports);
        // Removing these in sequence can require proving clearance from a
        // wall which is itself part of the repair. Heal them in one call.
        let mut gone = land.tips;
        gone.push(land.face);
        gone.extend(carried.iter().map(|r| r.face));
        pay(&mut budget, cx, faces.len())?;
        super::super::flat_end::include(body, carried, faces, &mut gone, &mut budget, cx)?;
        let mut removed = crate::direct::stage(
            cx,
            &mut budget,
            |cx| scx_local::delete_picks_alone(body, &gone, cx).map_err(OffsetError::Local),
            |out| Some(&out.report),
        )?;
        let mut went = BTreeSet::new();
        gone_on(&removed.changes.faces, &mut budget, cx, |o| {
            went.insert(o);
        })?;
        for id in carried
            .iter()
            .flat_map(|r| r.supports)
            .chain([land.wall, land.cap])
            .chain(faces.iter().copied())
        {
            pay(&mut budget, cx, 1)?;
            if went.contains(&id.origin())
                || removed.body.face(id).map(Face::surface) != body.face(id).map(Face::surface)
            {
                return Err(bad());
            }
        }
        cx.metered(&mut budget, |cx| crate::join::gate(&mut removed.body, cx))?;
        let moved = cx.metered(&mut budget, |cx| step(&removed.body, cx))?;
        let (p, n) = outward_plane(moved.body.face(land.cap).ok_or_else(bad)?).ok_or_else(bad)?;
        let (_, before) = outward_plane(body.face(land.cap).ok_or_else(bad)?).ok_or_else(bad)?;
        if n.cross(before).length() > EPS
            || n.dot(before) <= 0.
            || moved.body.face(land.wall).map(Face::surface)
                != body.face(land.wall).map(Face::surface)
        {
            return Err(bad());
        }
        // A split or a second rim between these supports would make the
        // edge to chamfer ambiguous. The wall also has to be unchanged.
        {
            let mut rails = Vec::new();
            for u in moved.body.face(land.cap).ok_or_else(bad)?.uses() {
                pay(&mut budget, cx, 1)?;
                if u.edge().fins().any(|f| f.face == land.wall) {
                    rails.push(u.edge());
                }
            }
            let [rail] = rails.as_slice() else {
                return Err(bad());
            };
            if !matches!(
                rail.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            ) {
                return Err(bad());
            }
        }
        let old = body.face(land.face).ok_or_else(bad)?;
        // The old outer rail fixes the cone in space: the original setback would move the cone
        // along with the cap. Its circle is exact, a vertex on it is not.
        let foot = old
            .uses()
            .filter(|u| u.edge().fins().any(|f| f.face == land.wall))
            .find_map(|u| match u.edge().shape() {
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } => Some(c.frame().origin()),
                _ => None,
            })
            .ok_or_else(bad)?;
        let width = height(foot, n, p);
        if width <= body.resolution().zone().mm() {
            return Err(bad());
        }
        let carry = Carried {
            face: land.face,
            supports: [land.wall, land.cap],
            size: AskSize::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(width))),
            section: Section::Chord,
            route: Route::Reblend,
            linked: false,
            picked: false,
            stretches: None,
        };
        let stock = removed.kind().then(moved);
        let cut = cx.metered(&mut budget, |cx| {
            super::rebuild(
                body,
                &OwnSurfaces::new(),
                &[carry],
                stock,
                (&[], super::Offsetting::Faces, super::MixedPatch::Current),
                cx,
                |_, _| Ok(None),
            )
        })?;
        let out = if carried.is_empty() {
            cut
        } else {
            cx.metered(&mut budget, |cx| {
                super::apply_turn(
                    body,
                    carried,
                    cut,
                    (&[], super::MixedPatch::Current),
                    cx,
                    |_, _| Ok(None),
                )
            })?
        };
        gone_on(&out.changes.faces, &mut budget, cx, |_| ())?;
        let fresh = out.changes.faces.kept(land.face);
        let [new] = fresh.as_slice() else {
            return Err(bad());
        };
        let now = out.body.face(*new).ok_or_else(bad)?.surface();
        let extent = out.body.bounding_box().ok_or_else(bad)?;
        if !matches!(now, Surface::Cone(_))
            || !scx_surface::same_surface(old.surface(), now, &extent, body.resolution())
            || !scx_surface::same_surface(now, old.surface(), &extent, body.resolution())
        {
            return Err(bad());
        }
        Ok(out)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests;
