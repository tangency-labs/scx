// Written for solidcorex. Apache-2.0.
//! The wall edge that the rounds of its rim use up (row `PF10876`): [`super::leaning_rim`]'s
//! corner where the pair's rounds reach along the wall edge past its far end.
//!
//! The wall edge stops at an end face, the wall of a bore say. The pair's rounds grow down it, and
//! past some radius nothing straight is left of it: their mitre itself runs onto the end face.
//! The smaller round goes on along that mitre as before, and as the straight part shrinks to nothing its shape
//! doesn't change (t2 1361G).
//!
//! **Two ends**, told by where the ball leaves the walls for the pair's rounds, a section across the
//! wall edge ([`Past`]), or two where the walls lean apart. Where the end face is met before the first of them,
//! neither wall is left there, the ball rolls on the pair's
//! rounds alone, and the second pass is their mitre's round. Else the ball still touches a wall beside the
//! mitre's foot, and the mitre alone doesn't carry the round to its end: it is built
//! as if the end face were cut last. After the pair's rounds a wedge is put back where the
//! part ended ([`filled`]): the solid of the two walls and the shared face at the corner, its own two edges rounded
//! as the pair is, run on past the end face. The wall edge has a straight piece again, the smaller
//! round runs along it and the mitre as it does at a corner with room, and what the wedge added is
//! taken away once more ([`emptied`]). As sets, a part with the wedge put back, rounded and cut again
//! is the part less what the round takes, whatever the wedge covered.
//!
//! **Decided** from the body and the radii before anything is built ([`UsedUp::read`]): the wall edge ends at a
//! vertex of three edges, on one face that is no wall of it, a plane or the inside of a cylinder, none of
//! whose edges is picked, and the wedge's far end lies past it over the whole width of the smaller round, before a
//! bore's other side. Any other corner without room keeps its setback. After the first pass the
//! part's boundary within the wedge must be that one end face, or the blend is refused by name
//! ([`InsertError::EdgeUsedUp`]); so is a mitre that is not one edge from the end face to the
//! shared one. There is no second try.
//!
//! perf: for a wedge a solid, its two rounds and three Booleans at each such corner, which was refused before.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done};
use scx_brep::{
    Brep, Changes, EdgeId, Entity, FaceId, KeptIndex, Operand, Origin, Origins, VertexId,
};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::saddle::ROOM;
use crate::balance::{nested, noted};
use crate::crease::CreaseError;
use crate::insert::{MadeFace, RollRefusedWhy, blend_once};
use crate::keep_features::{carry_made, operand_origins};
use crate::past_opening::{faces_of, join_run_on};
use crate::{BlendAsk, BlendOptions, Blended, InsertError, Size};

/// The corner as [`super::leaning_rim`] read it.
pub(super) struct Rim {
    pub(super) vertex: VertexId,
    pub(super) wall: EdgeId,
    pub(super) plane: FaceId,
    /// The wall edge's unit direction from the vertex, and the pair edges'.
    pub(super) up: Vec3,
    pub(super) along: [Vec3; 2],
    pub(super) pair: [EdgeId; 2],
    /// The pair's radius, and the wall's.
    pub(super) radii: [f64; 2],
    /// How far along the wall edge each of the pair's rounds reaches: apart where the walls lean apart.
    pub(super) setbacks: [f64; 2],
    /// Where the pair's rails cross on the shared face: that many of each of `along` from the vertex.
    pub(super) crossing: [f64; 2],
}

/// A corner whose wall edge its rim's rounds use up, and the wedge put back at its end.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct UsedUp {
    wall: EdgeId,
    pair: [EdgeId; 2],
    /// The pair's radius.
    radius: f64,
    /// The face the wall edge ends on.
    end: FaceId,
    /// The rim's plane face.
    plane: FaceId,
    vertex: VertexId,
    past: Past,
}

/// What carries the smaller round to the end face.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Past {
    /// The mitre alone.
    Mitre,
    /// The mitre and the walls beside its foot, on a wedge put back. Its corners: the first four on
    /// the rim's plane from the vertex round, the others those moved along the wall edge.
    Wedge([Point3; 8]),
}

/// One unit of a walk over the part, which a stop ends too.
fn paid(budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    stop.check()?;
    budget.charge(1)?;
    Ok(())
}

/// Runs `walk` on `budget` and notes on the scratch what it charged, however it ends: a meter round this
/// blend reads its work there. `walk` runs nothing metered, whose work would be noted twice.
fn direct<T>(
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    walk: impl FnOnce(&mut Budget, &Stop) -> Result<T, InsertError>,
) -> Result<T, InsertError> {
    noted(budget, cx, |budget, cx| walk(budget, cx.stop))
}

/// Where a line enters the open behind an end face and where it leaves it again, along its
/// direction; `outward` points out of the part at the face's point `at`. `None` for a cylinder the
/// part lies within: what is behind its wall is all the outside, no span of the line.
fn open_behind(
    end: &Surface,
    (at, outward): (Point3, Vec3),
    from: Point3,
    up: Vec3,
) -> Option<[f64; 2]> {
    match end {
        Surface::Plane(p) => {
            let leaves = outward.dot(up);
            let at = (p.frame().origin() - from).dot(outward) / leaves;
            (leaves > 0.0 && at.is_finite()).then_some([at, f64::INFINITY])
        }
        Surface::Cylinder(c) => {
            let axis = c.frame().z().as_vec();
            let square = |v: Vec3| v - axis * v.dot(axis);
            let (p, d) = (square(from - c.frame().origin()), square(up));
            if outward.dot(square(at - c.frame().origin())) >= 0.0 {
                return None;
            }
            let radius = c.radius().mm();
            let (a, b) = (d.dot(d), p.dot(d));
            let within = b * b - a * (p.dot(p) - radius * radius);
            if !(a > 0.0 && within > 0.0) {
                return None;
            }
            let half = within.sqrt();
            let ends = [(-b - half) / a, (-b + half) / a];
            ends.iter().all(|t| t.is_finite()).then_some(ends)
        }
        _ => None,
    }
}

impl UsedUp {
    /// The wall edge.
    pub(super) const fn wall(&self) -> EdgeId {
        self.wall
    }

    /// The corner `rim` of `body` as one whose wall edge its rounds use up, with the wedge to put
    /// back (module docs); `None` where it is none.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's.
    pub(super) fn read(
        body: &Brep,
        rim: &Rim,
        picked: &BTreeSet<EdgeId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        paid(budget, stop)?;
        let (Some(edge), Some(v)) = (body.edge(rim.wall), body.vertex(rim.vertex)) else {
            return Ok(None);
        };
        let [a, b] = edge.ends();
        let far = if a == rim.vertex { b } else { a };
        let Some(w) = body.vertex(far).filter(|_| far != rim.vertex) else {
            return Ok(None);
        };
        // the one face at the far end that is no wall: three edges there
        let walls = faces_of(body, rim.wall);
        let mut end = None;
        let mut edges = 0;
        for e in w.edges() {
            paid(budget, stop)?;
            edges += 1;
            if edges > 3 {
                return Ok(None);
            }
            for f in faces_of(body, e.id()) {
                if walls.contains(&f) || end == Some(f) {
                    continue;
                }
                if end.is_some() {
                    return Ok(None);
                }
                end = Some(f);
            }
        }
        let Some(end) = end.filter(|_| edges == 3) else {
            return Ok(None);
        };
        let Some(face) = body.face(end) else {
            return Ok(None);
        };
        for f in face.uses() {
            paid(budget, stop)?;
            if picked.contains(&f.record().edge) {
                return Ok(None);
            }
        }
        let tol = body.resolution().approx().mm();
        let Some(surface) = crate::flat::read_as(body, end, tol, budget, stop)? else {
            return Ok(None);
        };
        // the part ends there: the wall edge runs out through the face
        let Some(outward) = crate::cliff::outward_on(body, end, &surface, w.point()) else {
            return Ok(None);
        };
        if outward.dot(rim.up) <= 0.0 {
            return Ok(None);
        }
        Ok(rim
            .past(v.point(), &surface, (w.point(), outward), tol)
            .map(|past| Self {
                wall: rim.wall,
                pair: rim.pair,
                radius: rim.radii[0],
                end,
                plane: rim.plane,
                vertex: rim.vertex,
                past,
            }))
    }
}

impl Rim {
    /// What carries the round to the face `end` that the wall edge from `v` ends on; `None` where
    /// the open behind it is too short for the round to end in.
    fn past(&self, v: Point3, end: &Surface, outward: (Point3, Vec3), tol: f64) -> Option<Past> {
        let [_, r] = self.radii;
        let [da, db] = self.along;
        let up = self.up;
        let square = |d: Vec3| Some((d - up * d.dot(up)).normalized()?.as_vec());
        let feet = [square(da)?, square(db)?];
        // the ball's contacts on the walls stand off the wall edge by the cotangent of half their angle
        let (cos, sin) = (feet[0].dot(feet[1]), feet[0].cross(feet[1]).length());
        let off = r * (1.0 + cos) / sin;
        let level = da.cross(db).normalized()?.as_vec();
        let rise = up.dot(level);
        // over the round's whole width, how far along the wall edge a cut across the round on a level
        // with the shared face lies past the end face, and before the open behind it ends
        let (mut past, mut before) = (f64::NEG_INFINITY, f64::INFINITY);
        for foot in [feet[0] * 0.0, feet[0] * off, feet[1] * off] {
            let [enters, leaves] = open_behind(end, outward, v + foot, up)?;
            let lag = foot.dot(level) / rise;
            past = past.max(enters + lag);
            before = before.min(leaves + lag);
        }
        // a wall is there from its own round's rail on, and up to the nearer rail neither is: only an
        // end within that leaves the ball to the rounds alone
        let [near, reach] = {
            let [a, b] = self.setbacks;
            [a.min(b), a.max(b)]
        };
        if past <= near && reach < before {
            return Some(Past::Mitre);
        }
        let past = past.max(reach + ROOM * tol);
        if !(past.is_finite() && before - past > 2.0 * ROOM * tol) {
            return None;
        }
        // clear of both by the smaller radius, or halfway between them
        let long = (past + r).min(f64::midpoint(past, before.min(past + 2.0 * r)));
        // along the pair edges: past the rails' crossing on the shared face and the contacts on the walls
        let wide = [da, db]
            .map(|d| off / d.cross(up).length())
            .into_iter()
            .chain(self.crossing)
            .fold(0.0, f64::max)
            + r;
        let on = [v, v + da * wide, v + (da + db) * wide, v + db * wide];
        let down = up * long;
        let [a, b, c, d] = on;
        let all = [a, b, c, d, a + down, b + down, c + down, d + down];
        all.iter()
            .all(|p| p.to_array().iter().all(|x| x.is_finite()))
            .then_some(Past::Wedge(all))
    }
}

/// What [`filled`] put back, to be taken away again ([`emptied`]).
pub(crate) struct PutBack {
    wall: EdgeId,
    /// The solid the wedge added to the part.
    void: Brep,
    /// Its faces that are the end face's.
    of_end: BTreeSet<FaceId>,
    /// The face the wall edge ended on, on the body asked.
    end: FaceId,
}

/// `cause` at the corner of the wall edge `edge`.
fn refused(edge: EdgeId, cause: CreaseError) -> InsertError {
    cause.or(|cause| InsertError::EdgeUsedUp { edge, cause })
}

/// `a` with `b` by `how`, on what `budget` has left.
fn step(
    a: &Brep,
    b: &Brep,
    how: BooleanOp,
    wall: EdgeId,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<scx_boolean::NoItems>, InsertError> {
    nested(budget, cx, |cx| boolean(a, b, how, cx)).map_err(|e| {
        if crate::carry_on::stops(e.kind()) {
            crate::carry_on::stopped(e.kind(), cx)
        } else {
            refused(wall, CreaseError::Boolean(e))
        }
    })
}

/// The wedge of a corner, rounded.
struct Wedge {
    body: Brep,
    /// What is left of its wall edge.
    wall: Vec<EdgeId>,
    /// The mitre of its rounds.
    mitre: Vec<EdgeId>,
}

/// The wedge of `u`, its two edges on the rim's plane rounded as the pair is.
fn wedge(
    u: &UsedUp,
    corners: &[Point3; 8],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Wedge, InsertError> {
    let rings = [
        [0, 1, 2, 3],
        [7, 6, 5, 4],
        [0, 4, 5, 1],
        [1, 5, 6, 2],
        [2, 6, 7, 3],
        [3, 7, 4, 0],
    ];
    let [a, b, _, d, below, ..] = *corners;
    // seen from outside each ring runs counter-clockwise or, for a corner handed the other way, all do
    // clockwise
    let turned = (b - a).cross(d - a).dot(below - a) > 0.0;
    let rings = rings.map(|mut ring| {
        if turned {
            ring.reverse();
        }
        ring
    });
    let made = cx.metered(budget, |cx| scx_make::polyhedron(corners, &rings, cx));
    let block = made
        .map_err(|e| {
            if crate::carry_on::stops(e.kind()) {
                crate::carry_on::stopped(e.kind(), cx)
            } else {
                refused(u.wall, CreaseError::Make(e))
            }
        })?
        .body;
    let from_to = |p: Point3, q: Point3| {
        let near = |x: Point3, y: Point3| (x - y).length() <= block.resolution().zone().mm();
        let mut found = block.edges().filter(|e| {
            let [s, t] = e.ends().map(|v| block.vertex(v).map(scx_brep::Vertex::point));
            matches!((s, t), (Some(s), Some(t)) if near(s, p) && near(t, q) || near(s, q) && near(t, p))
        });
        found.next().map(scx_brep::Edge::id)
    };
    let (Some(x), Some(y), Some(wall)) = (from_to(a, b), from_to(a, d), from_to(a, below)) else {
        return Err(refused(u.wall, CreaseError::NoRound));
    };
    let asks = [BlendAsk {
        edges: vec![x, y],
        size: Size::Radius(Length::from_mm(u.radius)),
        section: Section::Circle,
    }];
    let round = cx.metered(budget, |cx| {
        blend_once(&block, &asks, &BlendOptions::default(), cx)
    })?;
    // its corner's vertex goes, and the edge that comes of it is the rounds' mitre
    let ends = block.edge(wall).map(scx_brep::Edge::ends);
    let corner = ends.into_iter().flatten().find(|&v| {
        let mut at = block
            .vertex(v)
            .into_iter()
            .flat_map(scx_brep::Vertex::edges);
        at.any(|e| e.id() == x)
    });
    let edges = &round.done.changes.edges;
    let of_corner = |os: &Origins| corner.is_some_and(|v| os.contains(Origin::Vertex(v)));
    let mitre = edges.created.iter().filter(|(_, os)| of_corner(os));
    Ok(Wedge {
        wall: edges.kept(wall),
        mitre: mitre.map(|(e, _)| *e).collect(),
        body: round.done.body,
    })
}

/// What [`mitre`] looks up in the first pass, read once for all the corners.
struct FirstPass {
    /// The faces made for each asked edge.
    made: BTreeMap<EdgeId, BTreeSet<FaceId>>,
    /// What is left of each end face and rim's plane, one set for all the corners on it.
    left: BTreeMap<FaceId, BTreeSet<FaceId>>,
}

impl FirstPass {
    fn read(
        changes: &Changes,
        made: &[MadeFace],
        used: &[&UsedUp],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let mut of: BTreeMap<EdgeId, BTreeSet<FaceId>> = BTreeMap::new();
        for m in made {
            paid(budget, stop)?;
            of.entry(m.edge()).or_default().insert(m.face());
        }
        let kept = kept_faces(changes, budget, stop)?;
        let mut left = BTreeMap::new();
        for f in used.iter().flat_map(|u| [u.end, u.plane]) {
            paid(budget, stop)?;
            if let Entry::Vacant(at) = left.entry(f) {
                at.insert(set_of(kept.of(f), budget, stop)?);
            }
        }
        Ok(Self { made: of, left })
    }
}

/// `faces` as a set, paid for by the face.
fn set_of(
    faces: impl Iterator<Item = FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, InsertError> {
    let mut out = BTreeSet::new();
    for f in faces {
        paid(budget, stop)?;
        out.insert(f);
    }
    Ok(out)
}

/// Where the faces went in `changes`, paid for by the entry.
fn kept_faces(
    changes: &Changes,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<KeptIndex<FaceId>, InsertError> {
    changes.faces.kept_index(|n| {
        stop.check()?;
        budget.charge(n as u64)?;
        Ok(())
    })
}

/// Whether the vertex `v` lies on one of `faces`.
fn lies_on(
    body: &Brep,
    v: VertexId,
    faces: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    for e in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
        for f in e.fins() {
            paid(budget, stop)?;
            if faces.contains(&f.face) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The mitre of the pair's rounds on `body`, the first pass's: the one edge between a face of each,
/// from the wall edge's end face to the rim's plane.
///
/// # Errors
///
/// [`RollRefusedWhy::NoArc`] where there is none, or more than one; a spent budget or a stop.
fn mitre(
    u: &UsedUp,
    body: &Brep,
    first: &FirstPass,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EdgeId, InsertError> {
    let [one, other] = u.pair.map(|e| first.made.get(&e));
    let none = BTreeSet::new();
    let [ends, plane] = [u.end, u.plane].map(|f| first.left.get(&f).unwrap_or(&none));
    let mut found = BTreeSet::new();
    for x in one
        .into_iter()
        .flatten()
        .filter_map(|&f| body.face(f))
        .flat_map(scx_brep::Face::uses)
    {
        paid(budget, stop)?;
        let e = x.record().edge;
        let Some(edge) = body.edge(e).filter(|_| !found.contains(&e)) else {
            continue;
        };
        let mut between = false;
        for f in edge.fins() {
            paid(budget, stop)?;
            between |= other.is_some_and(|o| o.contains(&f.face));
        }
        if !between {
            continue;
        }
        let [s, t] = edge.ends();
        let mut runs = |s, t| {
            Ok::<_, InsertError>(
                lies_on(body, s, ends, budget, stop)? && lies_on(body, t, plane, budget, stop)?,
            )
        };
        if runs(s, t)? || runs(t, s)? {
            found.insert(e);
        }
    }
    let mut found = found.into_iter();
    match (found.next(), found.next()) {
        (Some(mitre), None) => Ok(mitre),
        _ => Err(InsertError::RollRefused {
            vertex: u.vertex,
            why: RollRefusedWhy::NoArc,
        }),
    }
}

/// Those of `at` that stand between two edges of the same two faces, which [`join_run_on`] may take
/// out; the others it would only look at.
fn joints(
    body: &Brep,
    at: &BTreeSet<VertexId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<VertexId>, InsertError> {
    let mut out = Vec::new();
    for &v in at {
        paid(budget, stop)?;
        let mut edges = 0;
        let mut faces = BTreeSet::new();
        for e in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
            edges += 1;
            for f in e.fins() {
                paid(budget, stop)?;
                faces.insert(f.face);
            }
            if edges > 2 || faces.len() > 2 {
                break;
            }
        }
        if edges == 2 && faces.len() == 2 {
            out.push(v);
        }
    }
    Ok(out)
}

/// `changes` with the mitre said to come from the wall edge of `u` it stands for and from their vertex,
/// as a mitre above a wall edge does, beside what it came from.
fn stands_for(changes: &mut Changes, mitre: EdgeId, u: &UsedUp) {
    let mut from = vec![Origin::Edge(u.wall), Origin::Vertex(u.vertex)];
    let made = &mut changes.edges.created;
    match made.binary_search_by(|(e, _)| e.cmp(&mitre)) {
        Ok(i) => {
            if let Some((_, os)) = made.get_mut(i) {
                from.extend_from_slice(os.as_slice());
                *os = Origins::new(from);
            }
        }
        // an edge the pass did not make is its own
        Err(i) => made.insert(i, (mitre, Origins::new(from))),
    }
}

/// The corners of `used` whose round the mitre alone carries, and the others with their wedges.
type Parted<'u> = (Vec<&'u UsedUp>, Vec<(&'u UsedUp, &'u [Point3; 8])>);

/// `used` by what carries each round ([`Parted`]).
fn parted<'u>(
    used: &'u [UsedUp],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Parted<'u>, InsertError> {
    let (mut mitres, mut wedges) = (Vec::new(), Vec::new());
    for u in used {
        paid(budget, stop)?;
        match &u.past {
            Past::Mitre => mitres.push(u),
            Past::Wedge(corners) => wedges.push((u, corners)),
        }
    }
    Ok((mitres, wedges))
}

/// The edges of `body` that come from each of `walls`, by the corner it belongs to: from `made`, a pass's
/// created edges, read once for all of them. A corner with none has an empty list.
fn from_walls<'c>(
    body: &Brep,
    made: impl Iterator<Item = &'c (EdgeId, Origins)>,
    walls: &BTreeMap<EdgeId, VertexId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<VertexId, Vec<EdgeId>>, InsertError> {
    let mut out = BTreeMap::new();
    for (&wall, &v) in walls {
        paid(budget, stop)?;
        out.insert(v, body.edge(wall).map(|_| wall).into_iter().collect());
    }
    for (e, from) in made {
        paid(budget, stop)?;
        for o in from.as_slice() {
            paid(budget, stop)?;
            let Origin::Edge(wall) = o else { continue };
            let of = walls.get(wall).and_then(|v| out.get_mut(v));
            if let Some(of) = of.filter(|of: &&mut Vec<EdgeId>| of.last() != Some(e))
                && body.edge(*e).is_some()
            {
                of.push(*e);
            }
        }
    }
    Ok(out)
}

/// What the second pass rounds at each corner of `used` whose round the mitre alone carries, on
/// `first` as [`filled`] left it: the mitre, which stands for the wall edge there, so that no arc joins
/// it.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn mitres(
    first: &Done<crate::insert::NoItems>,
    used: &[UsedUp],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<BTreeMap<VertexId, Vec<EdgeId>>, InsertError> {
    direct(cx, budget, |budget, stop| {
        let mut walls = BTreeMap::new();
        for u in used {
            paid(budget, stop)?;
            if u.past == Past::Mitre {
                walls.insert(u.wall, u.vertex);
            }
        }
        if walls.is_empty() {
            return Ok(BTreeMap::new());
        }
        let made = first.changes.edges.created.iter();
        from_walls(&first.body, made, &walls, budget, stop)
    })
}

/// `first`, the pair's rounds on the body asked, with the wedge of each of `used` put back at its
/// corner, its wall edge the wedge's.
///
/// # Errors
///
/// [`InsertError::EdgeUsedUp`] where a step does not finish, or the part ends within a wedge on anything
/// but the wall edge's own end face; a spent budget or a stop.
pub(crate) fn filled(
    first: Blended,
    used: &[UsedUp],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(Blended, Vec<PutBack>), InsertError> {
    if used.is_empty() {
        return Ok((first, Vec::new()));
    }
    let Blended {
        done,
        mut made,
        mut corners,
        ends: _,
    } = first;
    let (mut body, mut changes, work) = (done.body, done.changes, done.report.work);
    let began = budget.used();
    let tool = Operand::from_raw(1);
    let mut put_back = Vec::new();
    // the mitres on the first pass's body, whose history carries them past the wedges
    let wedges = direct(cx, budget, |budget, stop| {
        let (mitres, wedges) = parted(used, budget, stop)?;
        if !mitres.is_empty() {
            let read = FirstPass::read(&changes, &made, &mitres, budget, stop)?;
            for u in mitres {
                let mitre = mitre(u, &body, &read, budget, stop)?;
                stands_for(&mut changes, mitre, u);
            }
        }
        Ok(wedges)
    })?;
    for (u, corners_of) in wedges {
        let Wedge {
            body: block,
            wall,
            mitre,
        } = wedge(u, corners_of, cx, budget)?;
        let void = step(&block, &body, BooleanOp::Subtract, u.wall, cx, budget)?;
        let of_end = direct(cx, budget, |budget, stop| {
            let ends = kept_faces(&changes, budget, stop)?;
            let ends = set_of(ends.of(u.end), budget, stop)?;
            let mut of_end = BTreeSet::new();
            for (f, from) in &void.changes.faces.created {
                for o in from.as_slice() {
                    paid(budget, stop)?;
                    match *o {
                        Origin::Operand(op, Entity::Face(g)) if op == tool => {
                            if !ends.contains(&g) {
                                return Err(refused(u.wall, CreaseError::PastEnds));
                            }
                            of_end.insert(*f);
                        }
                        _ => {}
                    }
                }
            }
            Ok(of_end)
        })?;
        if of_end.is_empty() || void.body.lumps().count() != 1 {
            return Err(refused(u.wall, CreaseError::PastEnds));
        }
        let full = step(&body, &block, BooleanOp::Union, u.wall, cx, budget)?;
        let added = operand_origins(full.changes, |e| match e {
            Entity::Edge(e) if wall.contains(&e) => vec![Origin::Edge(u.wall)],
            // as a mitre at a corner with room comes of the vertex
            Entity::Edge(e) if mitre.contains(&e) => vec![Origin::Vertex(u.vertex)],
            _ => vec![Origin::Free],
        });
        carry_made(&mut made, &mut corners, &added, &full.body);
        changes = changes.then(added, &full.body, |o| o);
        // the mitre is one edge again where the end face cut it
        let at = direct(cx, budget, |budget, stop| {
            let mut at = BTreeSet::new();
            for m in &made {
                paid(budget, stop)?;
                if !u.pair.contains(&m.edge()) {
                    continue;
                }
                let face = full.body.face(m.face());
                for x in face.into_iter().flat_map(scx_brep::Face::uses) {
                    paid(budget, stop)?;
                    let ends = full.body.edge(x.record().edge).map(scx_brep::Edge::ends);
                    at.extend(ends.into_iter().flatten());
                }
            }
            joints(&full.body, &at, budget, stop)
        })?;
        let (joined, joins) =
            join_run_on(full.body, &at, cx).ok_or_else(|| refused(u.wall, CreaseError::NoRound))?;
        carry_made(&mut made, &mut corners, &joins, &joined);
        changes = changes.then(joins, &joined, |o| o);
        body = joined;
        put_back.push(PutBack {
            wall: u.wall,
            void: void.body,
            of_end,
            end: u.end,
        });
    }
    let report = crate::insert::reported(&body, work + (budget.used() - began));
    Ok((
        Blended::new(Done::new(body, changes, report), made, corners),
        put_back,
    ))
}

/// `done` with what [`filled`] put back taken away again.
///
/// # Errors
///
/// [`InsertError::EdgeUsedUp`] where a Boolean does not finish; a spent budget or a stop.
pub(crate) fn emptied(
    mut done: Blended,
    put_back: &[PutBack],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Blended, InsertError> {
    let work = done.done.report.work;
    let began = budget.used();
    for p in put_back {
        let cut = step(
            &done.done.body,
            &p.void,
            BooleanOp::Subtract,
            p.wall,
            cx,
            budget,
        )?;
        let ends: Vec<FaceId> = direct(cx, budget, |budget, stop| {
            let ends = kept_faces(&done.done.changes, budget, stop)?;
            Ok(set_of(ends.of(p.end), budget, stop)?.into_iter().collect())
        })?;
        let changes = operand_origins(cut.changes, |e| match e {
            Entity::Face(f) if p.of_end.contains(&f) => {
                ends.iter().map(|f| Origin::Face(*f)).collect()
            }
            _ => vec![Origin::Free],
        });
        let (mut made, mut corners) = (done.made, done.corners);
        carry_made(&mut made, &mut corners, &changes, &cut.body);
        let work = work + (budget.used() - began);
        let changes = done.done.changes.then(changes, &cut.body, |o| o);
        let report = crate::insert::reported(&cut.body, work);
        done = Blended::new(Done::new(cut.body, changes, report), made, corners);
    }
    Ok(done)
}

#[cfg(test)]
mod tests;
