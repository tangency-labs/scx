// Written for solidcorex. Apache-2.0.
//! A foot blend that a move leaves hanging (row `PF13159`; the pin's `hanging_feet`, #39443, which
//! counts such feet over the whole body before and after). A post stands on a plate, a round or a
//! chamfer about its foot. The plate's boundary moves in under the foot: a side, or a corner's round or
//! chamfer beside it, or a pocket's wall. The plate goes from under the foot and the foot is left as it was,
//! with an underside of its own in the plate's plane, where the part made in that place has the foot
//! cut by the boundary.
//!
//! **Asked of the result, not of what the boundary touched at the start.** An underside is always a face
//! the move made, so the faces beside each face made are read, and those that were feet before the move and
//! did not hang then. Which side moved, how far, and by what route it was built does not matter.
//!
//! **A foot is told by how it lies, not by its surface's kind**, so a net and the surface it copies read
//! alike. Beside the flat it stands on it is tangent to it (a round) or leans up from it (a chamfer), and it
//! ends up a wall that rises past it: tangent to it, or in a hollow edge. The wall of a post without a blend
//! is upright or meets its top in an outer edge; a post left standing out over the edge is not refused here.
//! It stands up from its flat, so it does not meet it in an outer edge: there it goes down behind the flat's plane, like a
//! side wall that slants across a step and the step's riser. Such a wall is no foot on the riser, which looks back where
//! one flat of the step has gone past the other (row `PF13966`). That is read at the edge itself. How the face goes on
//! elsewhere does not tell: a bevel may run on in one face with the side of its plate.
//! It goes on round its post: it bends along an edge, or its next piece leans up from the same flat. One straight
//! round or bevel between two faces, a ramp or a gusset is a feature of its own, and where its wall ends beside it
//! is no plate drawn from under a foot (row `PF8955`).
//!
//! **An underside lies under its foot.** A foot stands up from the plane of its flat, so where it hangs it meets the
//! underside in an outer edge, or a round smoothly. The faces of a flat hollow can read as a foot about one of
//! its walls. Where a wall stops at the plane of the next one and leaves a flat lip there, the lip lies in that plane
//! and looks back too, but the face beside it goes on behind the plane and meets the lip in a hollow edge: nothing
//! hangs (row `PF13598`).
//!
//! **The lower flat of a step is no foot on its riser.** In the floor of a pocket it leans up from a riser that leans
//! back, ends up the walls, and a wall that slants beside the step is the next piece round. Where the other flat goes down
//! past it, the riser turns over and comes to lie under it as an underside would (row `PF14454`). It is told by both flats
//! of the step: before the move the riser goes up from the one to the other, which runs level with it, and afterwards down,
//! between the same faces at its sides, which look the same way. Where another face has come to end it there, more than the riser has changed.
//! The next bevel or cone round a post runs level with no side of the plate that has gone past it, and is named.

use std::collections::{BTreeMap, BTreeSet, btree_map::Entry};

use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, FaceSide, Origin, Use, UseGeom};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::error::LocalError;

/// Below this the sine between two normals counts as none: a net's normals are read to about 1e-8.
const PARALLEL: f64 = 1.0e-6;

/// One edge of a face with another across it, read at the middle of the edge.
#[derive(Debug, Clone, Copy)]
struct Across {
    face: FaceId,
    at: Point3,
    ends: [Point3; 2],
    /// The way out of the material, of the face itself.
    own: Vec3,
    /// The same of the face across.
    other: Vec3,
    /// From the edge into the face itself.
    into: Vec3,
    /// Whether the face itself is seen to bend along the edge.
    bends: bool,
}

impl Across {
    /// Whether the edge lies above the flat across `p`, its ends too.
    fn is_above(&self, p: &Self, zone: f64) -> bool {
        let above = |q: Point3| (q - p.at).dot(p.other) > zone;
        above(self.at) && self.ends.iter().all(|&e| above(e))
    }

    /// Whether the edge lies on the flat across `p`, which goes on across it.
    fn is_on(&self, p: &Self, zone: f64) -> bool {
        let on = |q: Point3| (q - p.at).dot(p.other).abs() <= zone;
        on(self.at)
            && self.ends.iter().all(|&e| on(e))
            && self.other.dot(p.other) > 0.0
            && self.other.cross(p.other).length() <= PARALLEL
    }

    /// Whether the face across is the wall a blend up from the flat across `p` ends in: above the flat, and tangent
    /// to a round, or in a hollow edge with a bevel and steeper than it.
    fn is_wall(&self, p: &Self, zone: f64) -> bool {
        let hollow = self.other.dot(self.into);
        let round = p.own.cross(p.other).length() <= PARALLEL;
        self.is_above(p, zone)
            && if round {
                hollow > -PARALLEL
            } else {
                hollow > PARALLEL && self.other.dot(p.other) < self.own.dot(p.other) - PARALLEL
            }
    }
}

/// Whether the face of `rail` faces another way a quarter and three quarters along its edge than at the middle.
/// Both circles of a whole cone have their middles at one angle, so the middles alone do not show it.
fn bends(rail: Use<'_>) -> bool {
    let UseGeom::Pcurve { curve, interval } = rail.geom() else {
        return false;
    };
    let normal = |part: f64| {
        let t = interval.min() + interval.length() * part;
        let n = rail
            .face()
            .surface()
            .normal(curve.point(t), [Approach::Above; 2]);
        n.map(scx_num::math::UnitVec3::as_vec)
    };
    let middle = normal(0.5);
    [0.25, 0.75].into_iter().any(|part| {
        middle
            .zip(normal(part))
            .is_some_and(|(n, m)| n.cross(m).length() > PARALLEL || n.dot(m) < 0.0)
    })
}

/// The faces of one body, each read once.
struct Read<'b> {
    body: &'b Brep,
    uses: BTreeMap<FaceId, BTreeMap<EdgeId, Use<'b>>>,
    across: BTreeMap<FaceId, Vec<Across>>,
}

/// The plate a foot stands on: a point of it and its way out.
type Flat = (Point3, Vec3);

/// The way out of the material of the face of `rail` at the middle of its edge, and the way into the face there.
fn at_middle(rail: Use<'_>) -> Option<(Vec3, Vec3)> {
    let UseGeom::Pcurve { curve, interval } = rail.geom() else {
        return None;
    };
    let EdgeShape::Curve {
        curve: edge,
        interval: over,
    } = rail.edge().shape()
    else {
        return None;
    };
    let face = rail.face();
    let front = face
        .surface()
        .normal(curve.point(interval.mid()), [Approach::Above; 2])?
        .as_vec();
    let along = edge.tangent_dir(over.mid(), Approach::Above)?.as_vec();
    let along = if rail.sense() == Sense::Forward {
        along
    } else {
        -along
    };
    let solid = |side| face.shell(side).region().is_solid();
    let out = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => front,
        (true, false) => -front,
        _ => return None,
    };
    Some((out, front.cross(along)))
}

impl<'b> Read<'b> {
    const fn new(body: &'b Brep) -> Self {
        Self {
            body,
            uses: BTreeMap::new(),
            across: BTreeMap::new(),
        }
    }

    /// The use of `e` by `f`, from the index of its edges, made on the first ask: a unit an edge.
    fn use_of(
        &mut self,
        f: FaceId,
        e: EdgeId,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<Option<Use<'b>>, LocalError> {
        let of = match self.uses.entry(f) {
            Entry::Occupied(o) => o.into_mut(),
            Entry::Vacant(v) => {
                let mut of = BTreeMap::new();
                for u in self.body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
                    crate::room::pay(1, budget, stop)?;
                    of.entry(u.edge().id()).or_insert(u);
                }
                v.insert(of)
            }
        };
        Ok(of.get(&e).copied())
    }

    /// The faces across the edges of `f`: a unit an edge, and the index of each face across that is no plane.
    fn across(
        &mut self,
        f: FaceId,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<Vec<Across>, LocalError> {
        if let Some(read) = self.across.get(&f) {
            crate::room::pay(read.len(), budget, stop)?;
            return Ok(read.clone());
        }
        let mut out = Vec::new();
        for u in self.body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
            crate::room::pay(1, budget, stop)?;
            let edge = u.edge();
            let Some(((own, into), at)) = at_middle(u).zip(edge.middle()) else {
                continue;
            };
            let ends = [edge.start().point(), edge.end().point()];
            let bends = bends(u);
            for n in edge.fins() {
                crate::room::pay(1, budget, stop)?;
                if n.face == f {
                    continue;
                }
                let other = match flat(self.body, n.face) {
                    Some((_, out)) => Some(out),
                    None => self
                        .use_of(n.face, edge.id(), (&mut *budget, stop))?
                        .and_then(at_middle)
                        .map(|(out, _)| out),
                };
                out.extend(other.map(|other| Across {
                    face: n.face,
                    at,
                    ends,
                    own,
                    other,
                    into,
                    bends,
                }));
            }
        }
        self.across.insert(f, out.clone());
        Ok(out)
    }

    /// The flats that `f` is a foot blend on (module docs): each edge pair of its once.
    fn stands_on(
        &mut self,
        f: FaceId,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<Vec<Flat>, LocalError> {
        let zone = self.body.resolution().zone().mm();
        let sides = self.across(f, (&mut *budget, stop))?;
        let mut out: Vec<Flat> = Vec::new();
        for p in &sides {
            crate::room::pay(1, budget, stop)?;
            let lean = p.own.dot(p.other);
            let outer = p.other.dot(p.into) < -PARALLEL;
            if lean <= PARALLEL
                || outer
                || !level_face(self.body, p.face)
                || out.iter().any(|q| one(*q, (p.at, p.other), zone))
            {
                continue;
            }
            crate::room::pay(sides.len(), budget, stop)?;
            if self.rises_to_wall(f, p, (&mut *budget, stop))?
                && self.goes_round(f, p, (&mut *budget, stop))?
            {
                out.push((p.at, p.other));
            }
        }
        Ok(out)
    }

    /// Whether the blend that `f` is a piece of, up from the flat across `p`, ends up a wall ([`Across::is_wall`]).
    /// A bevel divided across its height goes on up in its next piece, across an edge where the two are smooth: such
    /// pieces are followed, each read once, and the wall is looked for beside each. A plain taper ends in no wall
    /// however it is divided.
    fn rises_to_wall(
        &mut self,
        f: FaceId,
        p: &Across,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<bool, LocalError> {
        let zone = self.body.resolution().zone().mm();
        let (mut seen, mut todo) = (BTreeSet::from([f]), vec![f]);
        while let Some(g) = todo.pop() {
            for w in self.across(g, (&mut *budget, stop))? {
                crate::room::pay(1, budget, stop)?;
                if w.is_wall(p, zone) {
                    return Ok(true);
                }
                let smooth = w.own.dot(w.other) > 0.0 && w.own.cross(w.other).length() <= PARALLEL;
                if smooth && w.is_above(p, zone) && seen.insert(w.face) {
                    todo.push(w.face);
                }
            }
        }
        Ok(false)
    }

    /// Whether the blend that `f` is a piece of, up from the flat across `p`, goes on round its post: a piece bends
    /// along the flat or its wall, or the next one up from the flat faces another way. Pieces of one straight run go
    /// on into each other and turn nowhere, however many it was split into; each is read once.
    fn goes_round(
        &mut self,
        f: FaceId,
        p: &Across,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<bool, LocalError> {
        if p.bends {
            return Ok(true);
        }
        let zone = self.body.resolution().zone().mm();
        let above = |q: Point3| (q - p.at).dot(p.other) > zone;
        let (mut seen, mut todo) = (BTreeSet::from([f]), vec![f]);
        while let Some(g) = todo.pop() {
            for w in self.across(g, (&mut *budget, stop))? {
                crate::room::pay(1, budget, stop)?;
                if w.bends && (w.is_wall(p, zone) || w.is_on(p, zone)) {
                    return Ok(true);
                }
                // up from the flat, and leaning at least half as much as this one does there: an upright end drawn
                // a hair off leans too
                let (own, other) = (w.own.dot(p.other), w.other.dot(p.other));
                let next = above(w.at)
                    && !w.ends.iter().all(|&e| above(e))
                    && other > PARALLEL
                    && other > 0.5 * own;
                if !next {
                    continue;
                }
                if w.own.cross(w.other).length() > PARALLEL {
                    return Ok(true);
                }
                if seen.insert(w.face) {
                    todo.push(w.face);
                }
            }
        }
        Ok(false)
    }

    /// The faces `f` ends in that lie in the plane it stands on and look the other way, `f` itself not
    /// behind that plane there (module docs), of
    /// `among` where that is given. That plane is `on`, or, where the flat moved as well, the one
    /// beside `f` now that faces as `on` does.
    fn undersides(
        &mut self,
        f: FaceId,
        on: Flat,
        among: Option<&BTreeSet<FaceId>>,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<BTreeSet<FaceId>, LocalError> {
        let zone = self.body.resolution().zone().mm();
        let sides = self.across(f, (&mut *budget, stop))?;
        let with = |n: Vec3| n.dot(on.1) > 0.0 && n.cross(on.1).length() <= PARALLEL;
        let mut flats = vec![on];
        flats.extend(
            sides
                .iter()
                .filter(|s| with(s.other))
                .map(|s| (s.at, s.other)),
        );
        let mut found = BTreeSet::new();
        for s in &sides {
            let behind = s.other.dot(s.into) > PARALLEL;
            if behind || !with(-s.other) || among.is_some_and(|a| !a.contains(&s.face)) {
                continue;
            }
            crate::room::pay(flats.len(), budget, stop)?;
            if flats.iter().any(|&on| one((s.at, -s.other), on, zone)) {
                found.insert(s.face);
            }
        }
        Ok(found)
    }

    /// The way out of `f` where it is flat as far as its edges tell, a net too: one way at the middle of each, and no
    /// bend along any.
    fn flat_way(
        &mut self,
        f: FaceId,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<Option<Vec3>, LocalError> {
        let sides = self.across(f, (&mut *budget, stop))?;
        let Some(way) = sides.first().map(|s| s.own) else {
            return Ok(None);
        };
        crate::room::pay(sides.len(), budget, stop)?;
        let flat = sides.iter().all(|s| !s.bends && level(s.own, way));
        Ok(flat.then_some(way))
    }

    /// Whether `riser` ends in another flat face than `tread` that runs level with it: in an outer edge (`over`), as the
    /// riser of a step does in the higher of its two treads, or in a hollow one, as it does in the lower.
    fn has_other_tread(
        &mut self,
        riser: FaceId,
        (tread, way): (FaceId, Vec3),
        over: bool,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<bool, LocalError> {
        for s in self.across(riser, (&mut *budget, stop))? {
            crate::room::pay(1, budget, stop)?;
            let bend = s.other.dot(s.into);
            let fits = if over {
                bend < -PARALLEL
            } else {
                bend > PARALLEL
            };
            if fits
                && s.face != tread
                && level(s.other, way)
                && self.flat_way(s.face, (&mut *budget, stop))?.is_some()
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The faces at the sides of the step whose lower tread is `f`, or `None` where it is none: flat, and one of the
    /// faces in the plane `on` that it stands on is a riser up to another that runs level with it.
    fn low_tread(
        &mut self,
        f: FaceId,
        on: Flat,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<Option<Vec<(FaceId, Vec3)>>, LocalError> {
        let zone = self.body.resolution().zone().mm();
        let Some(way) = self.flat_way(f, (&mut *budget, stop))? else {
            return Ok(None);
        };
        let (mut is, mut beside) = (false, Vec::new());
        let mut read = BTreeSet::new();
        for p in self.across(f, (&mut *budget, stop))? {
            crate::room::pay(1, budget, stop)?;
            if !one((p.at, p.other), on, zone) || !read.insert(p.face) {
                continue;
            }
            is |= self.has_other_tread(p.face, (f, way), true, (&mut *budget, stop))?;
            beside.extend(self.beside_step(p.face, (f, way), (&mut *budget, stop))?);
        }
        Ok(is.then_some(beside))
    }

    /// The faces that meet `riser` where its edge with `tread` ends, but for those that run level with that, and the way
    /// out of each.
    fn beside_step(
        &mut self,
        riser: FaceId,
        (tread, way): (FaceId, Vec3),
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<Vec<(FaceId, Vec3)>, LocalError> {
        let sides = self.across(riser, (&mut *budget, stop))?;
        crate::room::pay(sides.len(), budget, stop)?;
        // (a corner is one point, whichever edge it is read on)
        let key = |p: Point3| [p.x, p.y, p.z].map(f64::to_bits);
        let of_tread = sides.iter().filter(|s| s.face == tread);
        let ends: BTreeSet<[u64; 3]> = of_tread.flat_map(|s| s.ends.map(key)).collect();
        let mut found = Vec::new();
        for s in sides.iter().filter(|s| !level(s.other, way)) {
            crate::room::pay(1, budget, stop)?;
            if s.ends.iter().any(|&e| ends.contains(&key(e))) {
                found.push((s.face, s.other));
            }
        }
        Ok(found)
    }

    /// Whether each of `risers`, which the flat `f` ends in, goes down from it to another face that runs level with it,
    /// between faces that `same` holds of, each at the cost of `asks`.
    fn is_high_tread(
        &mut self,
        f: FaceId,
        risers: &BTreeSet<FaceId>,
        (asks, same): (usize, impl Fn((FaceId, Vec3)) -> bool),
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<bool, LocalError> {
        let Some(way) = self.flat_way(f, (&mut *budget, stop))? else {
            return Ok(false);
        };
        for &r in risers {
            if !self.has_other_tread(r, (f, way), false, (&mut *budget, stop))? {
                return Ok(false);
            }
            let beside = self.beside_step(r, (f, way), (&mut *budget, stop))?;
            crate::room::pay(beside.len() * asks, budget, stop)?;
            if !beside.into_iter().all(&same) {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// Whether two ways out are one.
fn level(a: Vec3, b: Vec3) -> bool {
    a.dot(b) > 0.0 && a.cross(b).length() <= PARALLEL
}

/// Whether `a` and `b` are one plane beside each other, facing one way.
fn one(a: Flat, b: Flat, zone: f64) -> bool {
    let reach = |p: Point3| p.x.abs() + p.y.abs() + p.z.abs();
    // (points read on curves, each within the zone, and rounded far out)
    let within = 2.0 * zone + 8.0 * f64::EPSILON * (reach(a.0) + reach(b.0));
    a.1.dot(b.1) > 0.0
        && a.1.cross(b.1).length() <= PARALLEL
        && (a.0 - b.0).dot(b.1).abs() <= within
}

/// The plane face `f`: a point and its way out.
fn flat(body: &Brep, f: FaceId) -> Option<Flat> {
    let face = body.face(f)?;
    let Surface::Plane(p) = face.surface() else {
        return None;
    };
    let z = p.frame().z().as_vec();
    let solid = |side| face.shell(side).region().is_solid();
    match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => Some((p.frame().origin(), z)),
        (true, false) => Some((p.frame().origin(), -z)),
        _ => None,
    }
}

/// Whether `f` can be the flat a foot stands on: a plane, or a net, which is not told from one here.
fn level_face(body: &Brep, f: FaceId) -> bool {
    matches!(
        body.face(f).map(scx_brep::Face::surface),
        Some(Surface::Plane(_) | Surface::Nurbs(_) | Surface::Procedural(_))
    )
}

/// The first foot blend of `body`, by its id, that hangs over an edge of its plate in `made`, what a move made of
/// `body` by `changes`, and did not in `body` (module docs).
///
/// # Errors
///
/// [`LocalError::Stopped`] and a spent budget.
///
/// **Cost.** A walk of the edges of each face made, of each face beside one, and of the faces beside those that are
/// no planes; an edge that leans up from a flat with the others of its face.
pub fn hanging_foot(
    body: &Brep,
    (made, changes): (&Brep, &Changes),
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Option<FaceId>, LocalError> {
    let mut new: BTreeSet<FaceId> = BTreeSet::new();
    let mut from: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    for (f, origins) in &changes.faces.created {
        crate::room::pay(1 + origins.as_slice().len(), budget, stop)?;
        new.insert(*f);
        let of = origins.iter().filter_map(|o| match o {
            Origin::Face(f) => Some(*f),
            _ => None,
        });
        from.entry(*f).or_default().extend(of);
    }
    let (mut was, mut now) = (Read::new(body), Read::new(made));
    // the edges of the faces made that can be undersides, each with the one face that asks, or none for several
    let mut asked: BTreeMap<EdgeId, Option<FaceId>> = BTreeMap::new();
    for &f in &new {
        // (an underside is flat)
        if !level_face(made, f) {
            continue;
        }
        for u in made.face(f).into_iter().flat_map(scx_brep::Face::uses) {
            crate::room::pay(1, budget, stop)?;
            match asked.entry(u.edge().id()) {
                Entry::Vacant(v) => {
                    v.insert(Some(f));
                }
                Entry::Occupied(mut o) if *o.get() != Some(f) => {
                    o.insert(None);
                }
                Entry::Occupied(_) => {}
            }
        }
    }
    // (many faces can meet in one edge: its list is read once, whoever asks)
    let mut beside: BTreeSet<FaceId> = BTreeSet::new();
    for (e, by) in asked {
        for n in made.edge(e).into_iter().flat_map(scx_brep::Edge::fins) {
            crate::room::pay(1, budget, stop)?;
            if by != Some(n.face) {
                beside.insert(n.face);
            }
        }
    }
    let mut found: Option<FaceId> = None;
    for g in beside {
        crate::room::pay(1, budget, stop)?;
        let mut before = from.get(&g).cloned().unwrap_or_default();
        if body.face(g).is_some() {
            before.insert(g);
        }
        for f in before {
            if found.is_some_and(|h| h <= f) {
                continue;
            }
            for on in was.stands_on(f, (&mut *budget, stop))? {
                let under = now.undersides(g, on, Some(&new), (&mut *budget, stop))?;
                if under.is_empty()
                    || !was
                        .undersides(f, on, None, (&mut *budget, stop))?
                        .is_empty()
                {
                    continue;
                }
                // (the lower flat of a step, which is the higher one now: its riser has turned over)
                if let Some(beside) = was.low_tread(f, on, (&mut *budget, stop))? {
                    // (a wall run on past its end looks the other way there)
                    let same = |(g, now): (FaceId, Vec3)| {
                        let of = from.get(&g);
                        let is = |f: &FaceId| *f == g || of.is_some_and(|of| of.contains(f));
                        beside.iter().any(|(f, was)| is(f) && was.dot(now) > 0.0)
                    };
                    if now.is_high_tread(g, &under, (beside.len(), same), (&mut *budget, stop))? {
                        continue;
                    }
                }
                found = Some(f);
            }
        }
    }
    Ok(found)
}
