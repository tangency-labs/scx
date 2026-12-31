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
//! **Strips** ([`Strips`]). A bend's own solid made of whole walls ends square at their far edges. Where a wall
//! bends on there, that end may stand out past the next wall: through it, where the thickness isn't the same
//! to both sides, or over its end, where that is shorter than the thickness. So the bend's solid is made of a
//! strip of each wall beside the edge, and the square ends of that lie in the walls' own solids. Where neither
//! wall bends on and the thickness is the same to both sides, the walls are taken whole.
//!
//! Inside a sharp bend, of less than a right angle, a side's square end reaches along the other wall by up to
//! `h / tan` of the angle. With the same thickness to both sides that is in the other wall's further half. Else it
//! would come through, so the sides are made without a strip twice that wide, which the bend has too
//! ([`notched`]).
//!
//! **Once.** All the uneven bends are taken apart at once, and a part is thickened by a route that does
//! not come back here ([`UnevenBends::Refused`]). A cut that leaves such a bend, its rim within a rounding
//! of [`SMOOTH_ANGLE`] from the edge's line, ends in the refusal.
//!
//! **Not built**, with the ordinary refusal ([`SheetWhy::Corner`]): two sides of a bend that hang
//! together another way (a ring of walls with one such bend), a wall that ends
//! or has a hole nearer the edge than the bend's solid needs, a rim that turns away on a curve that is not
//! square to the edge; a bend with a curved face, where strips are needed; with a wall not the same to both
//! sides also a sharp one whose rim turns away at a slant; more than the two rims at the bend's end, and
//! whatever a part or the union refuses.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, Edge, EdgeId, EdgeShape, FaceId, UseGeom, Vertex, VertexId, Voids};
use scx_curve::Curve;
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

/// How far a rim may leave the plane square to a bend's edge, in mm or as the cosine of its angle with the
/// edge, and count as square to it: well below the resolution.
const SQUARE: f64 = 1e-9;

/// An edge of two faces at an end of which the one's rim runs on and the other's turns away.
struct Uneven {
    edge: EdgeId,
    faces: [FaceId; 2],
    /// The planes the faces that go on are cut by.
    cuts: Vec<(FaceId, Plane)>,
    /// An end of the edge, and the edge's direction there.
    line: (Point3, Vec3),
    /// The way into each of `faces` from the edge, square to it.
    into: [Vec3; 2],
    /// The cotangent of the angle between them: above 0 in a sharp bend.
    cot: f64,
    /// Whether the rim that turns away leaves square to the edge, at every end of one.
    square: bool,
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
    let alike = matches!(how, Thicken::Both { .. }) && out == inside;
    let mut wide = Vec::new();
    for bend in &bends {
        // whole walls only where the thickness is the same to both sides and neither bends on
        let of = if alike && !bends_on(body, bend, budget, cx.stop)? {
            None
        } else {
            let Some(strips) = Strips::of(body, bend, reach, alike) else {
                return Ok(None);
            };
            Some(strips)
        };
        let least = of
            .as_ref()
            .map_or_else(|| square_ends(bend, reach), |s| s.least);
        if short(body, bend, least, budget, cx.stop)? {
            return Ok(None);
        }
        wide.push(of);
    }
    let bends: Vec<(Uneven, Option<Strips>)> = bends.into_iter().zip(wide).collect();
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
    for side in &sides {
        let next = notched(body, side, &bends, (how, join), budget, nested, cx)?;
        made = joined(made, next, budget, nested, cx)?;
    }
    say_inside(body, &sides, reach, &mut made, budget, cx.stop)?;
    made.report = made.report.plus_work(budget.used().saturating_sub(*nested));
    made.settle(cx.scratch, mark);
    Ok(Some(made))
}

/// How wide the strips beside a bend's edge are, where its own solid is not made of the whole walls.
struct Strips {
    /// The strip the bend's own solid is made of: past its mitre and past `left_out`. Its square ends
    /// are inside the walls' own solids, however the walls end farther off.
    kept: f64,
    /// The strip a side is made without in a sharp bend, twice as wide as the other side's square end
    /// reaches. `None` in one of a right angle or more.
    left_out: Option<f64>,
    /// How far from the edge the walls must go.
    least: f64,
}

impl Strips {
    /// `None` where the bend is not built so: a face of it is no plane, so that the angle
    /// between the walls is not one, or it is sharp and the rim that turns away is not square to the edge,
    /// where the strip left out would leave a gap above that rim.
    fn of(body: &Brep, bend: &Uneven, reach: f64, alike: bool) -> Option<Self> {
        let flat = |&f: &FaceId| {
            body.face(f)
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
        };
        // alike, a side's square end stays in the other wall's further half
        let sharp = bend.cot > SMOOTH_ANGLE && !alike;
        if !bend.faces.iter().all(flat) || (sharp && !bend.square) {
            return None;
        }
        // the mitre is `reach` times the half angle's cotangent off, inside; never less than twice
        // the angle's own, and more than that by its tangent
        let half = bend.cot + (1.0 + bend.cot * bend.cot).sqrt();
        let mitre = reach * half.max(1.0);
        Some(Self {
            kept: 1.25 * mitre,
            left_out: sharp.then(|| square_ends(bend, reach)),
            least: 1.5 * mitre,
        })
    }
}

/// Twice as far as the square end of one wall reaches along the other, `reach` the thicker side, and
/// no sliver.
fn square_ends(bend: &Uneven, reach: f64) -> f64 {
    reach * (2.0 * bend.cot).max(1.0)
}

/// The plane `wide` off the edge of `bend` in its face `f`, square to the face.
fn beside(body: &Brep, bend: &Uneven, f: FaceId, wide: f64) -> Result<Plane, OffsetError> {
    let into = (bend.faces.iter().zip(bend.into))
        .find_map(|(&g, into)| (g == f).then_some(into))
        .ok_or_else(defect)?;
    let Surface::Plane(wall) = body.face(f).ok_or_else(defect)?.surface() else {
        return Err(defect());
    };
    let at = bend.line.0 + into * wide;
    let frame = Frame::new(at, into, wall.frame().z().as_vec()).ok_or_else(defect)?;
    Ok(Plane::new(frame))
}

/// The two faces of `bend`, cut to end alike, and to their strips beside the edge where there are
/// such, thickened: an edit of the sheet.
fn mitred(
    body: &Brep,
    (bend, strips): &(Uneven, Option<Strips>),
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
        let mut planes = Vec::new();
        if let Some(strips) = strips {
            planes.push(beside(body, bend, f, strips.kept)?);
        }
        planes.extend(bend.cuts.iter().filter(|(g, _)| *g == f).map(|&(_, p)| p));
        left.cut(f, &planes, bend.edge, true, budget, nested, cx)?;
    }
    left.thickened(how, join, budget, nested, cx)
}

/// The part `side` of the sheet, without the strip beside a sharp bend it ends at, thickened.
fn notched(
    body: &Brep,
    side: &Part,
    bends: &[(Uneven, Option<Strips>)],
    (how, join): (Thicken, Join),
    budget: &mut Budget,
    nested: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Done<Thickened>, OffsetError> {
    let mut left = Cut::new(copied(body, side, budget, cx)?);
    for (bend, strips) in bends {
        let Some(wide) = strips.as_ref().and_then(|s| s.left_out) else {
            continue;
        };
        for f in bend.faces {
            if !side.faces.contains(&f) {
                continue;
            }
            let mut planes = vec![beside(body, bend, f, wide)?];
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

/// Whether a face of `bend` has a crease at another edge: whole, it would end square there, and stand out
/// past a neighbour that is shorter than the thickness, or not as high.
fn bends_on(
    body: &Brep,
    bend: &Uneven,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    pay(body.edge_slots(), budget, stop)?;
    Ok(body.edges().filter(|e| e.id() != bend.edge).any(|e| {
        let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        match *faces.as_slice() {
            [_] => false,
            _ if !faces.iter().any(|f| bend.faces.contains(f)) => false,
            [a, b] if a != b => ![e.start(), e.end()].iter().all(|&v| {
                let into = |f| off_edge(e, v, f).map(|(_, into)| into);
                into(a)
                    .zip(into(b))
                    .is_some_and(|(a, b)| apart(a, -b) <= SMOOTH_ANGLE)
            }),
            _ => true,
        }
    }))
}

/// Whether a wall of `bend` ends, or has a hole, nearer its edge than `least`: the square end of the
/// other would stand out past it. A rim that comes to the edge is read at its other end, any other by
/// its box.
fn short(
    body: &Brep,
    bend: &Uneven,
    least: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    pay(body.edge_slots(), budget, stop)?;
    let (at, on) = bend.line;
    let zone = body.resolution().zone().mm();
    let off = |p: Point3| (p - at).cross(on).length();
    for e in body.edges() {
        if e.id() == bend.edge || !e.fins().any(|f| bend.faces.contains(&f.face)) {
            continue;
        }
        let ends = [e.start(), e.end()].map(|v| off(v.point()));
        if ends.iter().any(|&d| d > zone && d < least) {
            return Ok(true);
        }
        if ends.iter().any(|&d| d <= zone) || is_line(e) {
            continue;
        }
        let Some(b) = e.bounding_box() else {
            return Ok(true);
        };
        let half = (b.max() - b.min()) / 2.0;
        if off(b.min() + half) - half.length() < least {
            return Ok(true);
        }
    }
    Ok(false)
}

fn is_line(e: Edge<'_>) -> bool {
    matches!(
        e.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    )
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
            Entry::Occupied(mut other) => {
                let other = other.get_mut();
                other.cuts.append(&mut bend.cuts);
                other.square &= bend.square;
            }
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
    // The other wall is cut along a line: a rim that is none is the same only where all of it is
    // square to the edge.
    if !is_line(ends.0) {
        let b = ends.0.curve_box()?;
        let half = (b.max() - b.min()) / 2.0;
        let spread = (on.x * half.x).abs() + (on.y * half.y).abs() + (on.z * half.z).abs();
        let mid = (b.min() + half - v.point()).dot(on).abs();
        if spread + mid > SQUARE {
            return None;
        }
    }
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
    let of = |f: FaceId| if f == wall { into } else { beside };
    Some(Uneven {
        edge: e.id(),
        faces,
        cuts,
        line: (v.point(), on),
        into: faces.map(of),
        cot,
        square: along.abs() <= SQUARE,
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
