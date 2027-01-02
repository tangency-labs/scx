// Written for solidcorex. Apache-2.0.
//! The holes in a round that a blend rolls onto (rows `PF11545`, `PF11546`).
//!
//! A blend wider than a face `F` beside its edge rolls over `F`'s smooth far edge onto the earlier
//! round `B` there ([`crate::tangent_roll`]). A hole whose mouth is on `B` is then in the blend's
//! band as one in `F` is, but on no face of the edge, so [`super::ahead`] passes it over: the
//! blend's rail on `B` ran into the mouth and the size was refused. Such a hole is a
//! [`Feature`] like the rest: filled, the part blended, and the hole cut again along its own axis,
//! `R0 \ (C \ B0)`.
//!
//! **Read** in the section square to a straight edge, in closed form: the ball on the edge's other
//! face, a plane, and on `B`, a cylinder along the edge. It rolls where it touches `B` past the
//! far edge; its contact there bounds the band. A chamfer has no such ball: its band is taken as
//! twice its size from the edge. A hole taken and not touched comes back as it was, so a hole in doubt is
//! taken. **A hole** here is a round one, its wall one cylinder all the way about, its mouth sharp
//! and convex all round and whole on `B` (the deletion does not heal one over two faces). Any other cut, a
//! net, or a cylinder as the edge's other face is not read and is left to the blend as before.

use core::f64::consts::TAU;
use std::rc::Rc;

use super::{
    BTreeMap, BTreeSet, Bend, BlendAsk, Brep, Character, EdgeShape, FaceId, Feature, Frame,
    InsertError, Point2, Point3, Segment, Sense, Surface, Through, UseGeom, Vec3, Walk,
    to_other_mouths,
};

use crate::Size;
use crate::error::PlanError;
use scx_brep::{EdgeId, VertexId};
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_surface::blend::Section;

/// The points read on an edge of a mouth, for how near the band it comes and where the frame stands: no
/// height of the prism is taken from them ([`super::fill_heights`]).
const POINTS: u32 = 32;

/// The part of `B` a blend rolls over, by the angle about `B`'s axis from the far edge.
struct Band {
    axis: Point3,
    /// From the axis to the far edge, and on into `B`: units, square to each other and the axis.
    out: Vec3,
    on: Vec3,
    /// The angle its contact is at.
    to: f64,
}

impl Band {
    fn angle(&self, p: Point3) -> f64 {
        let v = p - self.axis;
        fmath::atan2(v.dot(self.on), v.dot(self.out))
    }
}

/// The unit outward normal of the plane `face` at `at`.
fn plane_out(body: &Brep, face: FaceId, at: Point3) -> Option<Vec3> {
    let f = body.face(face)?;
    matches!(f.surface(), Surface::Plane(_)).then_some(())?;
    crate::cliff::outward_at(body, face, at)
}

/// The band on `onto` of the blend `ask` of the edge through `a` along `dir`, on the plane whose
/// outward normal is `g` and over the far edge through `far`. `None` where it does not roll there.
fn band(
    body: &Brep,
    ask: &BlendAsk,
    (a, dir): (Point3, Vec3),
    (g, bend): (Vec3, Bend),
    (onto, far): (FaceId, Point3),
    zone: f64,
) -> Option<Band> {
    let Surface::Cylinder(c) = body.face(onto)?.surface() else {
        return None;
    };
    let square = |v: Vec3| v - dir * v.dot(dir);
    let big = c.radius().mm();
    if Vec3::from(c.frame().z()).cross(dir).length() > zone / big {
        return None;
    }
    let axis = c.frame().origin();
    let t = square(far - axis);
    let out = t / t.length();
    let m = square(crate::cliff::outward_at(body, onto, far)?);
    // on from the edge past the far one
    let over = square(far - a);
    let on = over - out * over.dot(out);
    if over.length() <= zone || on.length() <= 0.5 * over.length() {
        return None;
    }
    let on = on / on.length();
    let size = ask.size.scale().mm();
    let to = match (&ask.size, ask.section) {
        (Size::Radius(_), Section::Circle) => {
            // the ball outside the material at a concave edge, in it at a convex one
            let side = if bend == Bend::Concave { size } else { -size };
            let reach = big + size.copysign(side * m.dot(out));
            if reach <= 0.0 {
                return None;
            }
            // its middle from the axis: `h` along the plane's normal, and across
            let h = square(a - axis).dot(g) + side;
            let across = g.cross(dir);
            let root = reach * reach - h * h;
            if root <= 0.0 {
                return None;
            }
            let of = |s: f64| {
                let v = g * h + across * s;
                fmath::atan2(v.dot(on), v.dot(out))
            };
            let [p, q] = [of(root.sqrt()), of(-root.sqrt())];
            if p.abs() <= q.abs() { p } else { q }
        }
        (Size::Chamfer(_), _) => (2.0 * size - over.length()) / big,
        _ => return None,
    };
    (to * big > zone).then_some(Band { axis, out, on, to })
}

/// How `edge` bends under a blend of `size`; `None` where that is not told (an edge that is not between
/// two faces, say), for this search to leave what stands there to the blend, whose own refusal names it.
///
/// # Errors
///
/// A spent budget and a stop.
fn bends(
    body: &Brep,
    edge: EdgeId,
    size: f64,
    walk: &mut Walk<'_>,
) -> Result<Option<Character>, InsertError> {
    match crate::plan::character(body, edge, size, walk.budget, walk.stop) {
        Ok(bend) => Ok(Some(bend)),
        Err(PlanError::Exhausted(e)) => Err(InsertError::Exhausted(e)),
        Err(PlanError::Stopped) => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    }
}

/// The wall of a round hole: its faces, all on one cylinder, and the edges it ends in.
struct Bore {
    walls: BTreeSet<FaceId>,
    /// Each edge it ends in, with the angle about the axis from its start to its end, as the wall's loop runs.
    ends: BTreeMap<EdgeId, f64>,
    /// Those edges by their vertices, a closed one twice.
    at: BTreeMap<VertexId, Vec<EdgeId>>,
}

/// What is read once for all bores and edges of a search.
#[derive(Default)]
struct Known {
    /// The bores, by their faces.
    bores: BTreeMap<FaceId, Rc<Bore>>,
    /// The boxes of the faces a wall was held against, and of the walls.
    boxes: BTreeMap<FaceId, Option<Extent3d>>,
    /// The line each edge asked about lies on, and its unit direction.
    lines: BTreeMap<EdgeId, Option<(Point3, Vec3)>>,
    /// [`beside`] of each face.
    rounds: BTreeMap<FaceId, Rc<[(EdgeId, FaceId)]>>,
    /// How many pairs of walls were held against each other.
    #[cfg(test)]
    pairs: usize,
}

impl Known {
    /// The box of `f`. Its first read goes over the face's outline for its region in uv and again for the
    /// records of its edges and their ends: all of that is paid before.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn boxed(
        &mut self,
        body: &Brep,
        f: FaceId,
        walk: &mut Walk<'_>,
    ) -> Result<Option<Extent3d>, InsertError> {
        if let Some(&known) = self.boxes.get(&f) {
            return Ok(known);
        }
        let read = match body.face(f) {
            None => None,
            Some(face) => {
                for u in face.uses() {
                    // the outline, the bounds of the uses, and the edge and its two ends
                    for _ in 0..5 {
                        walk.step()?;
                    }
                    for _ in 0..super::poles(u.geom()).div_ceil(super::POLES_PER_UNIT) {
                        walk.pay(1)?;
                    }
                }
                face.uv_box_by(|units| walk.pay(units))?;
                face.bounding_box()
            }
        };
        self.boxes.insert(f, read);
        Ok(read)
    }

    /// Whether the walls `a` and `b` are one stored surface, as [`super::one_wall`] tells two analytic ones.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn one_wall(
        &mut self,
        body: &Brep,
        (a, sa): (FaceId, &Surface),
        (b, sb): (FaceId, &Surface),
        walk: &mut Walk<'_>,
    ) -> Result<bool, InsertError> {
        #[cfg(test)]
        {
            self.pairs += 1;
        }
        let (Some(p), Some(q)) = (self.boxed(body, a, walk)?, self.boxed(body, b, walk)?) else {
            return Ok(false);
        };
        let over = p.union(q);
        Ok(crate::own_splits::rounding(&over)
            .is_some_and(|near| scx_surface::same_surface(sa, sb, &over, near)))
    }

    /// The line `edge` lies on within the zone, each pole of its curve paid for as it is read.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn line(
        &mut self,
        body: &Brep,
        edge: EdgeId,
        walk: &mut Walk<'_>,
    ) -> Result<Option<(Point3, Vec3)>, InsertError> {
        if let Some(&known) = self.lines.get(&edge) {
            return Ok(known);
        }
        let zone = body.resolution().zone().mm();
        let read = match body.edge(edge).map(scx_brep::Edge::shape) {
            Some(EdgeShape::Curve { curve, interval }) => {
                curve.line_within_paid(*interval, zone, || walk.step())?
            }
            _ => None,
        };
        self.lines.insert(edge, read);
        Ok(read)
    }

    /// [`beside`] of `face`.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn beside(
        &mut self,
        body: &Brep,
        face: FaceId,
        walk: &mut Walk<'_>,
    ) -> Result<Rc<[(EdgeId, FaceId)]>, InsertError> {
        if let Some(known) = self.rounds.get(&face) {
            return Ok(known.clone());
        }
        let read: Rc<[_]> = beside(body, face, walk)?.into();
        self.rounds.insert(face, read.clone());
        Ok(read)
    }

    /// The [`bore`] of `wall`.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn bore(
        &mut self,
        body: &Brep,
        wall: (FaceId, &Surface, &Frame),
        walk: &mut Walk<'_>,
    ) -> Result<Rc<Bore>, InsertError> {
        if let Some(known) = self.bores.get(&wall.0) {
            return Ok(known.clone());
        }
        let read = Rc::new(bore(body, wall, self, walk)?);
        self.bores
            .extend(read.walls.iter().map(|&f| (f, read.clone())));
        Ok(read)
    }
}

/// The [`Bore`] that `wall`, on a cylinder with this frame, is a face of.
///
/// The angle along an edge is that between its ends, and the turn it is in is told by its pcurve. The run in
/// `u` alone is no angle: `u` is not even along the circle, and each piece of a wall starts it where it likes.
///
/// # Errors
///
/// A spent budget and a stop.
fn bore(
    body: &Brep,
    (wall, surface, frame): (FaceId, &Surface, &Frame),
    known: &mut Known,
    walk: &mut Walk<'_>,
) -> Result<Bore, InsertError> {
    let [x, y, z] = [frame.x(), frame.y(), frame.z()].map(Vec3::from);
    let angle = |p: Point3| {
        let v = p - frame.origin();
        fmath::atan2(v.dot(y), v.dot(x))
    };
    let mut walls = BTreeSet::from([wall]);
    // the faces across the walls' edges that are another surface: the face about a mouth is met at each edge
    let mut others = BTreeSet::new();
    let mut front = vec![wall];
    while let Some(f) = front.pop() {
        let Some(face) = body.face(f) else { continue };
        for u in face.uses() {
            walk.step()?;
            for fin in u.edge().fins() {
                walk.step()?;
                let g = fin.face;
                if walls.contains(&g) || others.contains(&g) {
                    continue;
                }
                let alike = match body.face(g).map(scx_brep::Face::surface) {
                    Some(own @ Surface::Cylinder(_)) => {
                        known.one_wall(body, (wall, surface), (g, own), walk)?
                    }
                    _ => false,
                };
                if alike {
                    walls.insert(g);
                    front.push(g);
                } else {
                    others.insert(g);
                }
            }
        }
    }
    let (mut ends, mut at) = (BTreeMap::new(), BTreeMap::<_, Vec<_>>::new());
    for &f in &walls {
        let Some(face) = body.face(f) else { continue };
        let way = match face.surface() {
            Surface::Cylinder(c) if Vec3::from(c.frame().z()).dot(z) < 0.0 => -1.0,
            _ => 1.0,
        };
        let whole = face.surface().domain().u.period().unwrap_or(f64::NAN);
        for u in face.uses() {
            walk.step()?;
            let e = u.edge();
            let mut out = false;
            for fin in e.fins() {
                walk.step()?;
                out |= !walls.contains(&fin.face);
            }
            if !out {
                continue;
            }
            let run = match u.geom() {
                UseGeom::Pcurve { curve, interval } => {
                    (curve.point(interval.max()) - curve.point(interval.min())).x * u.sense().sign()
                }
                UseGeom::Point(_) => f64::NAN,
            };
            let between = angle(u.end().point()) - angle(u.start().point());
            let turns = way * run / whole - between / TAU;
            ends.insert(e.id(), between + TAU * turns.round());
            for v in [e.start().id(), e.end().id()] {
                at.entry(v).or_default().push(e.id());
            }
        }
    }
    Ok(Bore { walls, ends, at })
}

impl Bore {
    /// The mouth that `rim` is an edge of, and whether it is one closed line that goes once round the hole:
    /// two ends at each vertex, and the turns, each with its sign, a whole one. A line that turns half way
    /// round and back is none.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn mouth(
        &self,
        body: &Brep,
        rim: EdgeId,
        walk: &mut Walk<'_>,
    ) -> Result<(BTreeSet<EdgeId>, bool), InsertError> {
        let mut mouth = BTreeSet::from([rim]);
        let mut front = vec![rim];
        let mut seen = BTreeSet::new();
        let (mut turn, mut plain) = (0.0, true);
        while let Some(e) = front.pop() {
            turn += self.ends.get(&e).copied().unwrap_or(f64::NAN);
            let Some(e) = body.edge(e) else { continue };
            for v in [e.start().id(), e.end().id()] {
                walk.step()?;
                if !seen.insert(v) {
                    continue;
                }
                let on = self.at.get(&v).map_or(&[][..], Vec::as_slice);
                plain &= on.len() == 2;
                for &o in on {
                    walk.step()?;
                    if mouth.insert(o) {
                        front.push(o);
                    }
                }
            }
        }
        // each is a difference of angles at the ends, so a closed line's add up to whole turns but for rounding
        Ok((mouth, plain && (turn.abs() - TAU).abs() < 1e-6))
    }
}

/// The hole whose wall is `wall`, a cylinder, and whose mouth holds `rim`, where `band` reaches the
/// mouth on `onto` (module docs). `base` is the edge's face rolled off. The mouth's edges go into `tried`, so
/// that a mouth of many edges is read once.
fn hole(
    body: &Brep,
    (wall, rim, onto): (FaceId, EdgeId, FaceId),
    (band, base, size): (&Band, FaceId, f64),
    asked: &BTreeSet<EdgeId>,
    (known, tried): (&mut Known, &mut BTreeSet<EdgeId>),
    walk: &mut Walk<'_>,
) -> Result<Option<Feature>, InsertError> {
    let zone = body.resolution().zone().mm();
    let Some(Surface::Cylinder(c)) = body.face(wall).map(|f| f.surface().clone()) else {
        return Ok(None);
    };
    let (o, z) = (c.frame().origin(), Vec3::from(c.frame().z()));
    let q = c.radius().mm();
    let on = *c.frame();
    let bore = known.bore(body, (wall, &Surface::Cylinder(c), &on), walk)?;
    let (mouth, round) = bore.mouth(body, rim, walk)?;
    tried.extend(&mouth);
    if !round {
        return Ok(None);
    }
    let mut heights = [f64::INFINITY, f64::NEG_INFINITY];
    let mut near = f64::INFINITY;
    let mut seam = None;
    for &e in &mouth {
        walk.step()?;
        if asked.contains(&e) {
            return Ok(None);
        }
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let mut on = false;
        for fin in edge.fins() {
            walk.step()?;
            on |= fin.face == onto;
        }
        if !on {
            return Ok(None);
        }
        walk.pay(u64::from(POINTS / super::READ_PER_UNIT))?;
        let long = interval.max() - interval.min();
        for i in 0..=POINTS {
            let p = curve.point(interval.min() + long * f64::from(i) / f64::from(POINTS));
            seam.get_or_insert(p);
            let h = (p - o).dot(z);
            heights = [heights[0].min(h), heights[1].max(h)];
            near = near.min(band.angle(p));
        }
    }
    let big = (body.face(onto)).map_or(1.0, |f| match f.surface() {
        Surface::Cylinder(b) => b.radius().mm(),
        _ => 1.0,
    });
    // between two points read the mouth may come nearer by about the bow of the hole's own arc
    let bow = q * (1.0 - fmath::cos(TAU / f64::from(POINTS))) + zone;
    let (Some(seam), true) = (seam, near <= band.to + bow / big) else {
        return Ok(None);
    };
    // the dearest reading last, for a mouth in the band alone
    for &e in &mouth {
        let Some(Character::Sharp(Bend::Convex)) = bends(body, e, size, walk)? else {
            return Ok(None);
        };
    }
    let mid = o + z * f64::midpoint(heights[0], heights[1]);
    // a hole's wall looks at its axis, and the hole goes in from the mouth
    let from_axis = (seam - o) - z * (seam - o).dot(z);
    let hollow = crate::cliff::outward_at(body, wall, seam).is_some_and(|m| m.dot(from_axis) < 0.0);
    let Some(up) =
        crate::cliff::outward_at(body, onto, seam).map(|m| if m.dot(z) < 0.0 { -z } else { z })
    else {
        return Ok(None);
    };
    if !hollow {
        return Ok(None);
    }
    let Some(frame) = Frame::new(mid, up, from_axis) else {
        return Ok(None);
    };
    let ring = Segment::circle_seamed_at(Point2::ORIGIN, q, Point2::new(q, 0.0), Sense::Forward);
    let Some(ring) = ring else {
        return Ok(None);
    };
    let told = to_other_mouths(body, onto, (&bore.walls, &mouth), asked, walk)?;
    let faces = told.unwrap_or_else(|| bore.walls.clone());
    let mut leaves = false;
    for face in faces.iter().filter_map(|&f| body.face(f)) {
        for u in face.uses() {
            walk.step()?;
            let e = u.edge();
            if mouth.contains(&e.id()) {
                continue;
            }
            for fin in e.fins() {
                walk.step()?;
                leaves |= !faces.contains(&fin.face);
            }
        }
    }
    let undercut = faces.len() > bore.walls.len();
    Ok(Some(Feature {
        support: onto,
        faces: faces.into_iter().collect(),
        column: None,
        through: Some(Through {
            frame,
            segs: vec![ring],
            blind: !leaves,
            undercut,
            crossing: None,
            goes: super::Goes::Up,
            middle: None,
            far: f64::MAX,
            behind: None,
            ends_in_other: false,
            square: 1.0,
            along: None,
            base,
            opened: None,
        }),
        bores: Vec::new(),
        mouths: Vec::new(),
        open: leaves,
        beside: None,
        leans: false,
    }))
}

/// The edges of `face` with a face on a cylinder across them, each with that face.
///
/// # Errors
///
/// A spent budget and a stop.
fn beside(
    body: &Brep,
    face: FaceId,
    walk: &mut Walk<'_>,
) -> Result<Vec<(EdgeId, FaceId)>, InsertError> {
    let mut found = Vec::new();
    let Some(own) = body.face(face) else {
        return Ok(found);
    };
    for u in own.uses() {
        walk.step()?;
        let e = u.edge();
        for fin in e.fins().filter(|x| x.face != face) {
            walk.step()?;
            let round = |f: scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
            if body.face(fin.face).is_some_and(round) {
                found.push((e.id(), fin.face));
                break;
            }
        }
    }
    Ok(found)
}

/// The holes in the rounds that `asks` roll onto, each with the asked edge (module docs), but those with a face
/// in `taken`.
///
/// # Errors
///
/// A spent budget and a stop.
// perf: PF11545: the edges of the faces beside an asked straight edge between flat faces, and where one of
// them is smooth onto a cylinder along it, that face's own edges, each face once
pub(super) fn holes(
    body: &Brep,
    asks: &[BlendAsk],
    asked: &BTreeSet<EdgeId>,
    taken: &BTreeSet<FaceId>,
    walk: &mut Walk<'_>,
) -> Result<Vec<(EdgeId, Feature)>, InsertError> {
    holes_by(body, asks, (asked, taken), &mut Known::default(), walk)
}

/// [`holes`], with what is `known` read once.
///
/// # Errors
///
/// A spent budget and a stop.
fn holes_by(
    body: &Brep,
    asks: &[BlendAsk],
    (asked, taken): (&BTreeSet<EdgeId>, &BTreeSet<FaceId>),
    known: &mut Known,
    walk: &mut Walk<'_>,
) -> Result<Vec<(EdgeId, Feature)>, InsertError> {
    let zone = body.resolution().zone().mm();
    let mut found = Vec::new();
    // the faces of those found
    let mut ours = BTreeSet::new();
    for (ask, &edge) in asks
        .iter()
        .flat_map(|a| a.edges.iter().map(move |e| (a, e)))
    {
        walk.step()?;
        let Some(fins) = crate::flat_corner::two_faces(body, edge) else {
            continue;
        };
        let Some((a, dir)) = known.line(body, edge, walk)? else {
            continue;
        };
        let size = ask.size.scale().mm();
        for (off, other) in [(fins[0], fins[1]), (fins[1], fins[0])] {
            let (Some(g), Some(_)) = (plane_out(body, other, a), plane_out(body, off, a)) else {
                continue;
            };
            // the edges of the mouths read already for this edge
            let mut tried = BTreeSet::new();
            for &(far, onto) in known.beside(body, off, walk)?.iter() {
                walk.step()?;
                if far == edge {
                    continue;
                }
                // the cheap test: a wall beside the round that could be a hole's
                let rims = known.beside(body, onto, walk)?;
                if rims.is_empty() {
                    continue;
                }
                let Some((t, _)) = known.line(body, far, walk)? else {
                    continue;
                };
                let Some(Character::Sharp(bend)) = bends(body, edge, size, walk)? else {
                    continue;
                };
                let smooth = bends(body, far, size, walk)?;
                if !matches!(smooth, Some(Character::Smooth)) {
                    continue;
                }
                let Some(band) = band(body, ask, (a, dir), (g, bend), (onto, t), zone) else {
                    continue;
                };
                for &(rim, wall) in rims.iter() {
                    walk.step()?;
                    if tried.contains(&rim) || taken.contains(&wall) || ours.contains(&wall) {
                        continue;
                    }
                    let at = (wall, rim, onto);
                    let known = (&mut *known, &mut tried);
                    if let Some(f) = hole(body, at, (&band, off, size), asked, known, walk)?
                        && !f
                            .faces
                            .iter()
                            .any(|x| taken.contains(x) || ours.contains(x))
                    {
                        ours.extend(f.faces.iter().copied());
                        found.push((edge, f));
                    }
                }
            }
        }
    }
    Ok(found)
}

#[cfg(test)]
mod tests;
