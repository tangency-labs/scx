// Written for solidcorex. Apache-2.0.
//! The rims a concave line round reaches over past its ends' cuts (row PF10771).
//!
//! Every height over a wall is enclosed from what the body stores, its plane's frame and its
//! vertices' points: an origin far off along the wall would otherwise cancel a real height to
//! nothing. In doubt there is no wall, and what hangs over is refused as without this module.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, VertexId};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::expansion::{ExactVec3, Expansion, cross3, difference3, dot3, vec3};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use super::sides::pay;
use super::{Continued, Cut, FillWall, Round, at_ends};
use crate::{Bend, CornerEvent, CornerRoute, EndKind, InsertError, JoinKind, Plan, TurnKind};

/// A flat wall as a height is read over it: along the exact product of its frame's axes, which its
/// points are made with, away from the material.
pub(super) struct Level {
    origin: Point3,
    normal: ExactVec3,
    /// The unit normal, enclosed.
    unit: Vec3<Ivl>,
    size: Ivl,
}

impl Level {
    /// The plane through `origin` along `normal`.
    fn along(origin: Point3, normal: ExactVec3) -> Self {
        let [x, y, z] = normal.each_ref().map(Expansion::enclosure);
        let whole = Vec3::new(x, y, z);
        let size = whole.dot(whole).sqrt();
        Self {
            origin,
            normal,
            unit: whole.map(|c| c / size),
            size,
        }
    }

    /// The wall `continued` stands for: the face's own plane, or the plane it names.
    pub(super) fn of(body: &Brep, face: FaceId, (at, out): (Point3, Vec3)) -> Self {
        match body.face(face).map(Face::surface) {
            Some(Surface::Plane(p)) => Self::over(p, out),
            _ => Self::along(at, vec3(out)),
        }
    }

    /// The plane `p`, `out` the side of it that is away from the material.
    fn over(p: &Plane, out: Vec3) -> Self {
        let f = p.frame();
        let (x, y) = (vec3(f.x().as_vec()), vec3(f.y().as_vec()));
        let normal = if f.z().as_vec().dot(out) < 0.0 {
            cross3(&y, &x)
        } else {
            cross3(&x, &y)
        };
        Self::along(f.origin(), normal)
    }

    /// How far `q` stands out of the wall: an exact sum, rounded once.
    pub(super) fn height(&self, q: Point3) -> Ivl {
        dot3(&difference3(q, self.origin), &self.normal).enclosure() / self.size
    }

    /// How far a point `off` a place of height `base` stands out.
    fn from(&self, base: Ivl, off: Vec3<Ivl>) -> Ivl {
        base + off.dot(self.unit)
    }
}

/// `p - q`, enclosed.
fn between(p: Point3, q: Point3) -> Vec3<Ivl> {
    Vec3::new(
        Ivl::difference(p.x, q.x),
        Ivl::difference(p.y, q.y),
        Ivl::difference(p.z, q.z),
    )
}

/// A flat wall across a rim of a floor.
struct Wall {
    face: FaceId,
    /// Its plane's origin and outward unit normal, as [`Continued::Plane`] has them.
    plane: (Point3, Vec3),
    level: Level,
    /// The rims it stands on.
    rims: Vec<EdgeId>,
    /// The height of the floor's first corner over it.
    base: Ivl,
    /// Whether the whole floor lies behind it, once asked.
    behind: Option<bool>,
}

/// A flat face and the flat walls across its rims, read once however many rounds stand on it.
struct Floor<'a> {
    /// A corner of it, from which the others are measured.
    from: Point3,
    /// Its other corners.
    corners: Vec<Vec3<Ivl>>,
    /// Its rims that are no lines, each with a point on it.
    bent: Vec<(&'a Curve, Extent1d, Point3)>,
    /// Whether every rim was read.
    whole: bool,
    walls: Vec<Wall>,
    /// The rims with a face across that is no flat wall.
    other: Vec<EdgeId>,
}

impl<'a> Floor<'a> {
    /// The face `f`, `None` where it is not flat or has no rim. Each use and each of its rim's fins is
    /// paid for as it is read.
    fn read(
        body: &'a Brep,
        f: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        let Some(face) = body
            .face(f)
            .filter(|x| matches!(x.surface(), Surface::Plane(_)))
        else {
            return Ok(None);
        };
        let mut floor: Option<Self> = None;
        let mut seen: BTreeSet<VertexId> = BTreeSet::new();
        let mut walls: BTreeMap<FaceId, Option<usize>> = BTreeMap::new();
        for rim in face.uses().map(scx_brep::Use::edge) {
            pay(1, budget, stop)?;
            let floor = floor.get_or_insert_with(|| Self {
                from: rim.start().point(),
                corners: Vec::new(),
                bent: Vec::new(),
                whole: true,
                walls: Vec::new(),
                other: Vec::new(),
            });
            for v in [rim.start(), rim.end()] {
                if seen.insert(v.id()) {
                    floor.corners.push(between(v.point(), floor.from));
                }
            }
            match rim.shape() {
                EdgeShape::Curve { curve, interval } => {
                    if !matches!(curve, Curve::Line(_)) {
                        floor.bent.push((curve, *interval, rim.start().point()));
                    }
                }
                EdgeShape::Collapsed => floor.whole = false,
            }
            for g in rim.fins().map(|x| x.face) {
                pay(1, budget, stop)?;
                // (the floor on both sides, a line drawn on it, is no rim that ends it)
                if g == f {
                    continue;
                }
                let at = *walls.entry(g).or_insert_with(|| {
                    let normal = crate::runout::outward(body, g)?;
                    let Some(Surface::Plane(p)) = body.face(g).map(Face::surface) else {
                        return None;
                    };
                    let plane = (p.frame().origin(), normal);
                    let level = Level::of(body, g, plane);
                    floor.walls.push(Wall {
                        face: g,
                        plane,
                        base: level.height(floor.from),
                        level,
                        rims: Vec::new(),
                        behind: None,
                    });
                    Some(floor.walls.len() - 1)
                });
                match at.and_then(|k| floor.walls.get_mut(k)) {
                    Some(w) => w.rims.push(rim.id()),
                    None => floor.other.push(rim.id()),
                }
            }
        }
        Ok(floor)
    }

    /// Whether the whole floor is proved to lie behind wall `k`: its corners as they are stored, and
    /// each rim that is no line all along.
    fn behind(
        &mut self,
        k: usize,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let Some(wall) = self.walls.get_mut(k) else {
            return Ok(false);
        };
        if let Some(known) = wall.behind {
            return Ok(known);
        }
        let mut behind = self.whole;
        for off in &self.corners {
            if !behind {
                break;
            }
            pay(1, budget, stop)?;
            // (one that is no number is not behind)
            behind = wall.level.from(wall.base, *off).hi <= tol;
        }
        for (curve, over, on) in &self.bent {
            if !behind {
                break;
            }
            pay(1, budget, stop)?;
            behind = bulge(
                &wall.level,
                wall.plane.1,
                curve,
                (*over, *on),
                tol,
                budget,
                stop,
            )?
            .is_some_and(|most| most <= tol);
        }
        wall.behind = Some(behind);
        Ok(behind)
    }
}

/// How far `curve` over `over` stands out of `wall` at most, whose outward unit normal is `out` to
/// rounding: read from the point `on` of it, as an origin far off would widen it. `None` where it is
/// not read.
fn bulge(
    wall: &Level,
    out: Vec3,
    curve: &Curve,
    (over, on): (Extent1d, Point3),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, InsertError> {
    let Some(axis) = out.normalized() else {
        return Ok(None);
    };
    match curve.heights_and_far_over(over, on, axis, tol, budget, stop) {
        Ok(Some((heights, far))) => {
            // the axis is the wall's normal to rounding only
            let turned = wall.unit - axis.as_vec().map(Ivl::from);
            let slip = turned.dot(turned).sqrt() * Ivl::from(far);
            Ok(Some((wall.height(on) + heights.most + slip).hi))
        }
        Err(CurveError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(CurveError::Stopped) => Err(InsertError::Stopped),
        Ok(None) | Err(_) => Ok(None),
    }
}

/// The floors of a plan's rounds, each read when a round first stands on it.
#[derive(Default)]
pub(super) struct Floors<'a>(BTreeMap<FaceId, Option<Floor<'a>>>);

impl<'a> Floors<'a> {
    /// The walls past a rim of a flat face of the concave line round `r` that its region, up to the
    /// ends `cuts`, reaches over and `held` does not name yet (row PF10771): where two rounds'
    /// mitre runs out over the rim at a turn, or a rim that lies aslant the edge ends the band part
    /// of the way along. The region is kept behind each, continued up, as behind a wall along the
    /// edge ([`super::line_fill_walls`]).
    ///
    /// The region lies in the hull of its section's three corners at both ends (a concave round
    /// bends in towards the edge), so a wall none of the six is past is not reached. Only a plane
    /// that the whole face lies behind is one of these: it takes off the region nothing that stands
    /// over the face. The edge and its other foot lie behind it too. Any other rim leaves the region
    /// as it was, and what then hangs over it is refused ([`super::sides::lips`]). A rim that ends
    /// where the round does is that end's cut.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    // perf: PF10771: on every filled concave line round: each of its two flat faces' rims read once in
    // a plan, and one height of its rail at both ends over each flat wall there
    pub(super) fn walls_past(
        &mut self,
        body: &'a Brep,
        r: &Round,
        cuts: &[Option<Cut>; 2],
        held: &[FillWall],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<FillWall>, InsertError> {
        let mut walls: Vec<FillWall> = Vec::new();
        let [Some(a), Some(b)] = cuts.map(|c| c.and_then(|c| c.plain())) else {
            return Ok(walls);
        };
        if r.turned.is_some() || r.taper.is_some() || r.walled() {
            return Ok(walls);
        }
        pay(held.len(), budget, stop)?;
        let mut held: BTreeSet<FaceId> = held.iter().map(|w| w.face).collect();
        let dir = r.dir.map(Ivl::from);
        // from the edge's start along the edge to where the line through `foot` meets an end's plane
        let ends = [a, b].map(|(at, normal)| {
            let n = normal.map(Ivl::from);
            let start = dot3(&difference3(at, r.start), &vec3(normal)).enclosure();
            (start, n, dir.dot(n))
        });
        let corners = |foot: Vec3| {
            let foot = foot.map(Ivl::from);
            ends.map(|(start, n, along)| foot + dir * ((start - foot.dot(n)) / along))
        };
        let edge = corners(Vec3::new(0.0, 0.0, 0.0));
        let feet = r.feet.map(corners);
        for (k, f) in r.faces.iter().enumerate() {
            let (Some(rail), Some(other)) = (feet.get(k), feet.get(1 - k)) else {
                continue;
            };
            if !self.0.contains_key(f) {
                let read = Floor::read(body, *f, budget, stop)?;
                self.0.insert(*f, read);
            }
            let Some(Some(floor)) = self.0.get_mut(f) else {
                continue;
            };
            let start = between(r.start, floor.from);
            for i in 0..floor.walls.len() {
                pay(1, budget, stop)?;
                let Some(w) = floor.walls.get(i) else {
                    continue;
                };
                let height = |q: &Vec3<Ivl>| w.level.from(w.base, start + *q);
                if !rail.iter().any(|q| height(q).lo > tol) || held.contains(&w.face) {
                    continue;
                }
                // (one that is no number is not kept)
                if !edge.iter().chain(other).all(|q| height(q).hi <= -tol) {
                    continue;
                }
                let (face, (at, normal)) = (w.face, w.plane);
                let mut across = false;
                for e in &w.rims {
                    pay(1, budget, stop)?;
                    across |= *e != r.edge && !at_ends(body, r, *e);
                }
                if across && floor.behind(i, tol, budget, stop)? {
                    held.insert(face);
                    walls.push(FillWall {
                        wall: Continued::Plane { at, normal },
                        face,
                        within: None,
                    });
                }
            }
        }
        Ok(walls)
    }
}

/// Whether the flat face `floor` is a plate the whole plan stands on: every corner of it a mitre, a
/// smooth join or an end on a face (`routes`), every edge blended along it and concave, and the whole
/// of it behind the flat wall across every other edge of it. What a blend has past such a rim is cut
/// off by that wall, continued up ([`Floors::walls_past`]), however far it runs.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn plate(
    body: &Brep,
    plan: &Plan,
    routes: &[(VertexId, CornerRoute)],
    floor: FaceId,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    pay(routes.len(), budget, stop)?;
    let cut = |r: &CornerRoute| {
        matches!(
            r,
            CornerRoute::Built(
                CornerEvent::Turn(TurnKind::Mitre)
                    | CornerEvent::Join(JoinKind::Plain)
                    | CornerEvent::End(EndKind::OnEndFace)
            )
        )
    };
    if !routes.iter().all(|(_, r)| cut(r)) {
        return Ok(false);
    }
    let mut feet: BTreeSet<EdgeId> = BTreeSet::new();
    for c in plan.chains() {
        pay(1, budget, stop)?;
        if c.bend() != Bend::Concave {
            return Ok(false);
        }
        for e in c.chain().links().iter().flat_map(|l| l.pieces().iter()) {
            pay(1, budget, stop)?;
            let mut on = false;
            for fin in body.edge(e).into_iter().flat_map(scx_brep::Edge::fins) {
                pay(1, budget, stop)?;
                on |= fin.face == floor;
            }
            if !on {
                return Ok(false);
            }
            feet.insert(e);
        }
    }
    let Some(mut floor) = Floor::read(body, floor, budget, stop)? else {
        return Ok(false);
    };
    pay(floor.other.len(), budget, stop)?;
    if floor.other.iter().any(|e| !feet.contains(e)) {
        return Ok(false);
    }
    for i in 0..floor.walls.len() {
        let mut across = false;
        for e in floor.walls.get(i).into_iter().flat_map(|w| &w.rims) {
            pay(1, budget, stop)?;
            across |= !feet.contains(e);
        }
        if across && !floor.behind(i, tol, budget, stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests;
