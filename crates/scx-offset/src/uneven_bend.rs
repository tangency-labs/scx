// Written for solidcorex. Apache-2.0.
//! The thicken of a sheet where one wall of a bend ends and the other goes on (issue 3623): two
//! upright walls on one line, the one higher than the other.
//!
//! **Where.** At the end of an edge of two faces that make a crease, the open rim of the one runs on
//! along the edge's line, in that face or in a neighbour it goes over into with no crease, and the rim
//! of the other turns away. The edge is an uneven bend; the
//! ordinary thicken has no layer there that has both the mitre below and the square end above.
//!
//! A face that ends at such a seam just where it would be cut needs no cut.
//!
//! **Parts.** The sheet is taken apart at its uneven bends: what is left on each side of one is a part,
//! which ends at the edge as an open rim. Each bend's two faces are a part too, the wall that
//! goes on cut where the other ends, so that both end alike: by the plane through the edge's end that
//! holds the wall's normal and the other wall's rim, turned about the edge into this wall. Each part is
//! thickened as it would be alone, and they are united.
//!
//! **Why the union is the body meant.** The bend's cut wall lies in the whole one, so beside the mitre
//! its solid adds nothing to that wall's own. The square end of a part at the edge lies within the
//! wall's reach `h` of the edge. Outside the bend it is short of the mitre, which the bend has. Inside
//! one of a right angle or more it is over the other wall, in its solid. Past the bend's end the
//! wall that goes on has the square end of an open rim. So the solid has the mitre as far as both walls
//! go and a square end above.
//!
//! **A sharp bend**, of less than a right angle: inside it the square end reaches through the other wall,
//! by up to `h / tan` of the angle along its own. Where the thickness is the same to both sides that
//! is in the other wall's further half. Else the parts are made without a strip of the wall beside the
//! edge, twice that wide, which the bend has too ([`notched`]).
//!
//! A part of one face that ends at the bend and has no neighbour is all in the bend, and is left out.
//!
//! **Once.** All the uneven bends are taken apart at once, and a part is thickened by a route that does
//! not come back here ([`UnevenBends::Refused`]). A cut that leaves such a bend, its rim within a rounding
//! of [`SMOOTH_ANGLE`] from the edge's line, ends in the refusal.
//!
//! **Not built**, with the ordinary refusal ([`SheetWhy::Corner`]): two sides of a bend that hang
//! together another way (a ring of walls with one such bend), a wall that ends nearer
//! the edge than the other's square end reaches along it, more than the two rims at the bend's end, and whatever a part
//! or the union refuses.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, Edge, EdgeId, EdgeShape, FaceId, UseGeom, Vertex, VertexId, Voids};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::sweep_along::SMOOTH_ANGLE;
use scx_surface::{Plane, Surface};

use crate::error::{OffsetDefect, OffsetError};
use crate::join::Join;
use crate::shared_edge::{Part, copied, entries, joined, nested_in, pay, say_inside};
use crate::thicken::{Thicken, Thickened, UnevenBends, side_of, thicken_part};

fn defect() -> OffsetError {
    OffsetError::Defect(OffsetDefect::Geometry)
}

/// An edge of two faces at an end of which the one's rim runs on and the other's turns away.
struct Uneven {
    edge: EdgeId,
    faces: [FaceId; 2],
    /// The planes the faces that go on are cut by.
    cuts: Vec<(FaceId, Plane)>,
    /// An end of the edge, and the edge's direction there.
    line: (Point3, Vec3),
    /// A sharp bend's cotangent, and in each of `faces` the way into it from the edge, with a point of
    /// the edge; `None` for one of a right angle or more.
    sharp: Option<(f64, Point3, [Vec3; 2])>,
}

/// The thicken of a sheet the ordinary one refused at the vertex `at`; `None` where that is not the end
/// of an uneven bend, or a part or the union is not built. `nested` gains the work metered on
/// `budget` that noted its own.
pub(crate) fn thickened(
    body: &Brep,
    (at, how, join): (VertexId, Thicken, Join),
    budget: &mut Budget,
    nested: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Thickened>>, OffsetError> {
    let Some(v) = body.vertex(at) else {
        return Ok(None);
    };
    if ended(v).is_none() {
        return Ok(None);
    }
    match built(body, (how, join), budget, nested, cx) {
        Err(e) => match e.kind() {
            ErrorKind::Cancelled | ErrorKind::Exhausted => Err(e),
            _ => Ok(None),
        },
        made => made,
    }
}

fn built(
    body: &Brep,
    (how, join): (Thicken, Join),
    budget: &mut Budget,
    nested: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Thickened>>, OffsetError> {
    let bends = bends(body, budget, cx.stop)?;
    let Some(sides) = sides(body, &bends, budget, cx.stop)? else {
        return Ok(None);
    };
    let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    // a place is on one side of the whole sheet
    let how = side_of(body, &faces, how, budget, cx.stop)?;
    let [out, inside] = how.parts();
    let reach = out.max(inside);
    for bend in &bends {
        if short(body, bend, reach, budget, cx.stop)? {
            return Ok(None);
        }
    }
    let mark = cx.scratch.owed_mark();
    let mut made: Option<Done<Thickened>> = None;
    for bend in &bends {
        let next = mitred(body, bend, (how, join), budget, nested, cx)?;
        made = Some(match made {
            None => next,
            Some(so_far) => joined(so_far, next, budget, nested, cx)?,
        });
    }
    let mut made = made.ok_or_else(defect)?;
    let within = |p: &Part| {
        let mut faces = p.faces.iter();
        let (Some(f), None) = (faces.next(), faces.next()) else {
            return false;
        };
        let at = |b: &&Uneven| b.faces.contains(f);
        // cut, it is not whole in the bend
        bends.iter().any(|b| at(&b))
            && !bends
                .iter()
                .filter(at)
                .any(|b| b.cuts.iter().any(|c| c.0 == *f))
    };
    for side in sides.iter().filter(|p| !within(p)) {
        let next = notched(body, side, &bends, (how, join), budget, nested, cx)?;
        made = joined(made, next, budget, nested, cx)?;
    }
    say_inside(body, &sides, reach, &mut made, budget, cx.stop)?;
    made.report = made.report.plus_work(budget.used().saturating_sub(*nested));
    made.settle(cx.scratch, mark);
    Ok(Some(made))
}

/// The two faces of `bend`, cut to end alike, thickened: an edit of the sheet.
fn mitred(
    body: &Brep,
    bend: &Uneven,
    (how, join): (Thicken, Join),
    budget: &mut Budget,
    nested: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Done<Thickened>, OffsetError> {
    let mut pair = Part::default();
    pair.faces.extend(bend.faces);
    let sheet = copied(body, &pair, budget, cx)?;
    let mut left = Cut::new(sheet);
    for f in bend.faces {
        let planes: Vec<Plane> = (bend.cuts.iter())
            .filter(|(g, _)| *g == f)
            .map(|&(_, p)| p)
            .collect();
        left.cut(f, &planes, bend.edge, true, budget, nested, cx)?;
    }
    left.thickened(how, join, budget, nested, cx)
}

/// The part `side` of the sheet, without the strip beside a sharp bend it ends at, thickened.
fn notched(
    body: &Brep,
    side: &Part,
    bends: &[Uneven],
    (how, join): (Thicken, Join),
    budget: &mut Budget,
    nested: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Done<Thickened>, OffsetError> {
    let mut left = Cut::new(copied(body, side, budget, cx)?);
    let [out, inside] = how.parts();
    let alike = matches!(how, Thicken::Both { .. }) && out == inside;
    for bend in bends.iter().filter(|_| !alike) {
        let Some((cot, at, into)) = bend.sharp else {
            continue;
        };
        for (f, into) in bend.faces.into_iter().zip(into) {
            if !side.faces.contains(&f) {
                continue;
            }
            // twice as far as the square end reaches, and no sliver
            let reach = out.max(inside);
            let wide = reach * (2.0 * cot).max(1.0);
            let normal = body.face(f).ok_or_else(defect)?.surface();
            let Surface::Plane(wall) = normal else {
                return Err(defect());
            };
            let beside = Frame::new(at + into * wide, into, wall.frame().z().as_vec());
            let mut planes = vec![Plane::new(beside.ok_or_else(defect)?)];
            planes.extend(bend.cuts.iter().filter(|(g, _)| *g == f).map(|&(_, p)| p));
            left.cut(f, &planes, bend.edge, false, budget, nested, cx)?;
        }
    }
    // the strip gone, a neighbour of the wall may go on past it in its turn: not built
    if left.sheet.vertices().any(|v| ended(v).is_some()) {
        return Err(defect());
    }
    left.thickened(how, join, budget, nested, cx)
}

/// A part of the sheet as it is cut, and what became of the sheet's own.
struct Cut {
    sheet: Brep,
    so_far: Option<Changes>,
}

impl Cut {
    const fn new(sheet: Brep) -> Self {
        Self {
            sheet,
            so_far: None,
        }
    }

    /// The face at `edge` that is `f`, or a piece of it, cut by `planes`: of its pieces the one at
    /// the edge is kept, or it alone goes.
    #[allow(clippy::too_many_arguments)]
    fn cut(
        &mut self,
        f: FaceId,
        planes: &[Plane],
        edge: EdgeId,
        keep: bool,
        budget: &mut Budget,
        nested: &mut u64,
        cx: &mut Cx<'_>,
    ) -> Result<(), OffsetError> {
        if planes.is_empty() {
            return Ok(());
        }
        // a wall cut at another bend before may have its place under another id
        let here = at_edge(&self.sheet, edge);
        let face = if here.contains(&f) {
            f
        } else if let &[only] = here.as_slice() {
            only
        } else {
            return Err(defect());
        };
        let other: Vec<FaceId> = here.into_iter().filter(|&g| g != face).collect();
        let by: Vec<Surface> = planes.iter().map(|p| Surface::Plane(*p)).collect();
        let tools: Vec<Tool<'_>> = by.iter().map(Tool::Surface).collect();
        let cut = nested_in(budget, nested, cx, |cx| {
            split_faces(&self.sheet, &[face], &tools, cx)
        });
        let cut = cut.map_err(|e| match e.kind() {
            ErrorKind::Cancelled => OffsetError::Stopped,
            ErrorKind::Exhausted => OffsetError::Exhausted,
            _ => OffsetError::Boolean(e),
        })?;
        pay(
            self.sheet.face_slots() + cut.body.face_slots() + cut.body.edge_slots(),
            budget,
            cx.stop,
        )?;
        let at = at_edge(&cut.body, edge);
        let piece = (at.into_iter().find(|g| !other.contains(g))).ok_or_else(defect)?;
        let before: BTreeSet<FaceId> = (self.sheet.faces().map(scx_brep::Face::id))
            .filter(|&g| g != face)
            .collect();
        let pieces = cut.body.faces().map(scx_brep::Face::id);
        let gone: BTreeSet<FaceId> = pieces
            .filter(|g| !before.contains(g) && (*g == piece) != keep)
            .collect();
        let mut draft = cut.body.edit();
        draft
            .remove_faces(&gone, &BTreeSet::new(), &BTreeSet::new(), Voids::Joined)
            .map_err(|_| defect())?;
        let (left, taken) = draft
            .finish(cx.doc)
            .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
        pay(entries(&cut.changes) + entries(&taken), budget, cx.stop)?;
        let taken = cut.changes.then(taken, &left, |o| o);
        self.so_far = Some(match self.so_far.take() {
            None => taken,
            Some(before) => before.then(taken, &left, |o| o),
        });
        self.sheet = left;
        Ok(())
    }

    fn thickened(
        self,
        how: Thicken,
        join: Join,
        budget: &mut Budget,
        nested: &mut u64,
        cx: &mut Cx<'_>,
    ) -> Result<Done<Thickened>, OffsetError> {
        let mut made = nested_in(budget, nested, cx, |cx| {
            thicken_part(&self.sheet, how, join, UnevenBends::Refused, cx)
        })?;
        if let Some(taken) = self.so_far {
            pay(entries(&taken) + entries(&made.changes), budget, cx.stop)?;
            made.changes = taken.then(made.changes, &made.body, |o| o);
        }
        Ok(made)
    }
}

/// Whether a wall of `bend` ends nearer its edge than the square end of the other reaches along it,
/// `reach` the thicker side: that end would stand out past the wall. Read at the walls' corners.
fn short(
    body: &Brep,
    bend: &Uneven,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    pay(body.edge_slots(), budget, stop)?;
    let (at, on) = bend.line;
    let least = reach * bend.sharp.map_or(1.0, |(cot, ..)| (2.0 * cot).max(1.0));
    let zone = body.resolution().zone().mm();
    let mine = (body.edges()).filter(|e| e.fins().any(|f| bend.faces.contains(&f.face)));
    Ok(mine.flat_map(|e| [e.start(), e.end()]).any(|v| {
        let off = (v.point() - at).cross(on).length();
        off > zone && off < least
    }))
}

/// The faces at the edge `e` of `sheet`.
fn at_edge(sheet: &Brep, e: EdgeId) -> Vec<FaceId> {
    let fins = sheet.edge(e).map(|e| e.fins().map(|f| f.face).collect());
    fins.unwrap_or_default()
}

/// The sheet's uneven bends.
fn bends(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<Vec<Uneven>, OffsetError> {
    let mut found: BTreeMap<EdgeId, Uneven> = BTreeMap::new();
    for v in body.vertices() {
        pay(1 + v.edges().count(), budget, stop)?;
        let Some(mut bend) = ended(v) else {
            continue;
        };
        match found.entry(bend.edge) {
            Entry::Occupied(mut other) => other.get_mut().cuts.append(&mut bend.cuts),
            Entry::Vacant(none) => {
                none.insert(bend);
            }
        }
    }
    Ok(found.into_values().collect())
}

/// The uneven bend that ends at `v`, with the plane the wall that goes on there is cut by. `None`
/// where no such bend does, or more is there than the two rims and a seam the wall goes on over.
fn ended(v: Vertex<'_>) -> Option<Uneven> {
    let mut inner = Vec::new();
    let mut rims = Vec::new();
    for e in v.edges() {
        let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        match *faces.as_slice() {
            [a, b] if a != b => inner.push((e, [a, b])),
            [a] => rims.push((e, a)),
            _ => return None,
        }
    }
    let &[one, other] = rims.as_slice() else {
        return None;
    };
    match *inner.as_slice() {
        [bend] => ended_at(v, bend, [one, other], None),
        [a, b] => {
            ended_at(v, a, [one, other], Some(b)).or_else(|| ended_at(v, b, [one, other], Some(a)))
        }
        _ => None,
    }
}

/// [`ended`] with the bend the edge `e` of `faces`, and `seam` the other edge of two faces there.
fn ended_at(
    v: Vertex<'_>,
    (e, faces): (Edge<'_>, [FaceId; 2]),
    [one, other]: [(Edge<'_>, FaceId); 2],
    seam: Option<(Edge<'_>, [FaceId; 2])>,
) -> Option<Uneven> {
    // on along the edge, past its end
    let (back, _) = leaving(e, v)?;
    let on = -back;
    let runs_on = |rim: Edge<'_>| {
        let (t, _) = leaving(rim, v)?;
        Some(apart(t, on) <= SMOOTH_ANGLE)
    };
    let (goes, ends) = match (runs_on(one.0)?, runs_on(other.0)?) {
        (true, false) => (one, other),
        (false, true) => (other, one),
        _ => return None,
    };
    let [a, b] = faces;
    // the bend's face of the wall that goes on, and the one that ends
    let wall = if a == ends.1 {
        b
    } else if b == ends.1 {
        a
    } else {
        return None;
    };
    let (rim, _) = leaving(ends.0, v)?;
    let (normal, into) = off_edge(e, v, wall)?;
    // no crease: the walls run on into each other, and there is no mitre
    let (_, beside) = off_edge(e, v, ends.1)?;
    if apart(into, -beside) <= SMOOTH_ANGLE {
        return None;
    }
    let along = rim.dot(on);
    let turned = on * along + into * rim.cross(on).length();
    let needed = match seam {
        None if goes.1 == wall => true,
        // the wall goes on in its neighbour, over a seam with no crease
        Some((seam, [f, g])) if [[f, g], [g, f]].contains(&[wall, goes.1]) => {
            let (_, from) = off_edge(seam, v, wall)?;
            let (_, to) = off_edge(seam, v, goes.1)?;
            if apart(from, -to) > SMOOTH_ANGLE {
                return None;
            }
            let (way, _) = leaving(seam, v)?;
            if apart(way, turned) <= SMOOTH_ANGLE {
                // the wall's face ends where it would be cut
                false
            } else if (way - turned * way.dot(turned)).dot(on) > 0.0 {
                true
            } else {
                // it ends before that: a cut of the neighbour too, not built
                return None;
            }
        }
        _ => return None,
    };
    let mut cuts = Vec::new();
    if needed {
        let frame = Frame::new(v.point(), normal.cross(turned), normal)?;
        cuts.push((wall, Plane::new(frame)));
    }
    let cot = into.dot(beside) / into.cross(beside).length();
    // a hair under a right angle its square end reaches no farther than the resolution
    let sharp = (cot > SMOOTH_ANGLE).then(|| {
        let of = |f: FaceId| if f == wall { into } else { beside };
        (cot, v.point(), faces.map(of))
    });
    Some(Uneven {
        edge: e.id(),
        faces,
        cuts,
        line: (v.point(), on),
        sharp,
    })
}

/// The angle between two directions.
fn apart(a: Vec3, b: Vec3) -> f64 {
    fmath::atan2(a.cross(b).length(), a.dot(b))
}

/// The unit direction `e` leaves its end `v` in, and the curve's parameter and side there. `None` for an
/// edge with no curve, no direction there, or both ends at `v`.
fn leaving(e: Edge<'_>, v: Vertex<'_>) -> Option<(Vec3, (f64, Approach))> {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    let (start, end) = (e.start().id() == v.id(), e.end().id() == v.id());
    let (at, from, way) = match (start, end) {
        (true, false) => (interval.min(), Approach::Above, 1.0),
        (false, true) => (interval.max(), Approach::Below, -1.0),
        _ => return None,
    };
    let t = curve.tangent_dir(at, from)?.as_vec();
    Some((t * way, (at, from)))
}

/// The natural normal of `face` at the end `v` of its edge `e`, and the direction in the face square to
/// the edge there, both of unit length.
fn off_edge(e: Edge<'_>, v: Vertex<'_>, face: FaceId) -> Option<(Vec3, Vec3)> {
    let EdgeShape::Curve { curve: along, .. } = e.shape() else {
        return None;
    };
    let (_, (at, from)) = leaving(e, v)?;
    let u = e.uses().find(|u| u.face().id() == face)?;
    let UseGeom::Pcurve { curve, .. } = u.geom() else {
        return None;
    };
    let n = u.face().surface();
    let n = n.normal(curve.point(at), [Approach::Above; 2])?.as_vec();
    let t = along.tangent_dir(at, from)?.as_vec();
    Some((n, n.cross(t) * u.sense().sign()))
}

/// What the sheet is with its uneven `bends` apart, by the lowest face. `None` where there is no
/// such bend, or the two faces of one are still in one part.
fn sides(
    body: &Brep,
    bends: &[Uneven],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Part>>, OffsetError> {
    pay(body.face_slots() + body.edge_slots(), budget, stop)?;
    let apart: BTreeSet<EdgeId> = bends.iter().map(|b| b.edge).collect();
    let mut of: Vec<usize> = (0..body.face_slots()).collect();
    for e in body.edges().filter(|e| !apart.contains(&e.id())) {
        pay(e.fins().len(), budget, stop)?;
        let fins: Vec<usize> = e.fins().map(|f| f.face.index()).collect();
        for pair in fins.windows(2) {
            if let &[a, b] = pair {
                union_find::join(&mut of, a, b);
            }
        }
    }
    let mut one = |f: FaceId| union_find::root(&mut of, f.index());
    if bends.is_empty() || bends.iter().any(|b| one(b.faces[0]) == one(b.faces[1])) {
        return Ok(None);
    }
    let mut parts: BTreeMap<usize, Part> = BTreeMap::new();
    for f in body.faces() {
        parts.entry(one(f.id())).or_default().faces.insert(f.id());
    }
    let mut parts: Vec<Part> = parts.into_values().collect();
    parts.sort_by_key(|p| p.faces.first().copied());
    Ok(Some(parts))
}
