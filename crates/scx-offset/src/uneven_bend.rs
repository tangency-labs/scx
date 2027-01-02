// Written for solidcorex. Apache-2.0.
//! The thicken of a sheet where one wall of a bend ends and the other goes on (issue 3623): two
//! upright walls on one line, the one higher than the other.
//!
//! **Where.** At the end of an edge of two faces that make a crease, the open rim of the one runs on
//! along the edge's line, in that face or in a neighbour it goes over into with no crease, and the rim
//! of the other turns away. The edge is an uneven bend.
//!
//! **Chosen from the sheet**, before any layer is made ([`found`]). A straight rim runs on where its far
//! end is nearer to the edge's line than the resolution. The wall over such a rim goes along the crease,
//! so the ordinary thicken has no place where the two cross and no corner there. A straight rim that leans
//! further off is the ordinary thicken's, whose walls do cross. A rim that is a curve runs on where it
//! leaves within [`SMOOTH_ANGLE`] of the line: the ordinary thicken ends a crease between two planes alone.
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
//! Inside a sharp bend, of less than a right angle, a side's square end goes through the other wall: the corner
//! of it, the thickness `i` inside the bend off the edge, is `i` times the angle's cosine behind the other
//! sheet. Where the other wall is no thicker than that outside the bend, the corner would come through. So the
//! sides are made without a strip wider than the mitre, which the bend's solid has too ([`notched`]).
//!
//! **A slanted foot.** Where both walls end at the edge's other end, each goes as far as the mitre there. If an
//! edge of theirs leaves that end at a slant, one wall's square end inside the bend is over or under the
//! other's part of the corner, which the mitre alone leaves open. So there, too, the sides are made without
//! the strip. With no wall inside the bend no square end is in the corner, and nothing is left out.
//!
//! **A ring.** Where the two walls of a bend hang together another way (a ring of walls with one such bend),
//! they are one side, whose two ends would run into each other at the bend. It is made without the strips too.
//!
//! **Once.** All the uneven bends are taken apart at once, and a part is thickened by a route that does
//! not come back here ([`UnevenBends::Refused`]).
//!
//! **Not built**, with the refusal of a corner ([`SheetWhy::Corner`]) at the bend's end: a wall that ends
//! or has a hole nearer the edge than the bend's solid needs, a rim that turns away on a curve that is not
//! square to the edge; a bend with a curved face, where strips are needed; where the sides are made
//! without one, also a rim that turns away at a slant; more than the two rims at the bend's end, and
//! whatever a part or the union refuses. A side that isn't cut keeps its own refusal.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, Done, OwedMark};
use scx_brep::{
    Brep, Changes, Edge, EdgeId, EdgeShape, EntityChanges, FaceId, Origin, Origins, UseGeom,
    Vertex, VertexId, Voids,
};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::sweep_along::SMOOTH_ANGLE;
use scx_surface::{Plane, Surface};

use crate::error::{OffsetDefect, OffsetError, OffsetUnsupported, SheetWhy};
use crate::join::Join;
use crate::shared_edge::{
    Part, copied, entries, joined, nested_in, pay, say_inside, slots, without_others,
};
use crate::thicken::{Thicken, Thickened, UnevenBends, side_of, thicken_part};

fn defect() -> OffsetError {
    OffsetError::Defect(OffsetDefect::Geometry)
}

/// How far a rim may leave the plane square to a bend's edge, in mm or as the cosine of its angle with the
/// edge, and count as square to it: well below the resolution.
const SQUARE: f64 = 1e-9;

/// An edge of two faces at an end of which the one's rim runs on and the other's turns away.
pub(crate) struct Uneven {
    edge: EdgeId,
    /// The end where one wall goes on, the first found where both are such.
    at: VertexId,
    faces: [FaceId; 2],
    /// The planes the faces that go on are cut by.
    cuts: Vec<(FaceId, Plane)>,
    /// An end of the edge, and the edge's direction there.
    line: (Point3, Vec3),
    /// The way into each of `faces` from the edge, square to it.
    into: [Vec3; 2],
    /// The cotangent of the angle between them: above 0 in a sharp bend.
    cot: f64,
    /// Whether the faces' natural normals look into the bend.
    opens_up: bool,
    /// Whether the rim that turns away leaves square to the edge, at every end of one.
    square: bool,
    /// How the walls' edges leave an end where both end.
    foot: Foot,
}

/// How far the edges of a bend's two walls are from square to it where both walls end.
#[derive(Clone, Copy, Default)]
struct Foot {
    /// The greatest cosine of a straight one's angle with the bend.
    slope: f64,
    /// The farthest a curve goes from the plane square to the bend there, in mm.
    off: f64,
}

impl Uneven {
    /// How far off the edge the mitre is, `reach` the thicker side: `reach` times the half angle's
    /// cotangent inside, never less than twice the angle's own, which is more than the square ends reach.
    fn mitre(&self, reach: f64) -> f64 {
        let half = self.cot + (1.0 + self.cot * self.cot).sqrt();
        reach * half.max(1.0)
    }

    /// Whether the walls' edges at the foot leave the plane square to the bend, by the resolution `zone`
    /// or more as far as a strip beside the edge goes.
    fn slanted_foot(&self, reach: f64, zone: f64) -> bool {
        self.foot.slope * KEPT * self.mitre(reach) >= zone || self.foot.off >= zone
    }
}

/// How wide the strip of a bend's own solid is, in mitres.
const KEPT: f64 = 1.25;

/// The refusal of `bend` at its end.
fn corner(bend: &Uneven) -> OffsetError {
    let vertex = bend.at;
    OffsetError::Unsupported(OffsetUnsupported::Sheet(SheetWhy::Corner { vertex }))
}

/// `e` of a part or a union, or the refusal of `bend` where it is one: a place it names may be none of the
/// sheet's. A stop, a spent budget and a defect stay what they are.
fn at_corner(e: OffsetError, bend: &Uneven) -> OffsetError {
    match e.kind() {
        ErrorKind::Cancelled | ErrorKind::Exhausted | ErrorKind::Defect => e,
        _ => corner(bend),
    }
}

/// The thicken of `body`, whose uneven bends are `bends`, one or more ([`found`]); `mark` is where the
/// operation's notes begin. `nested` gains the work metered on `budget` that noted its own.
pub(crate) fn thickened(
    body: &Brep,
    bends: Vec<Uneven>,
    (how, join, mark): (Thicken, Join, OwedMark),
    budget: &mut Budget,
    nested: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Done<Thickened>, OffsetError> {
    let (sides, rings) = sides(body, &bends, budget, cx.stop)?;
    let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    // a place is on one side of the whole sheet
    let how = side_of(body, &faces, how, budget, cx.stop)?;
    let [low, high] = how.span();
    let (out, inside) = (high, low.abs());
    let reach = out.max(inside);
    let alike = out == inside;
    let zone = body.resolution().zone().mm();
    let mut all: Vec<(Uneven, Option<Strips>)> = Vec::new();
    for bend in bends {
        // whole walls only where the thickness is the same to both sides, neither bends on and both feet are
        // square
        // the thickness inside the bend and outside it
        let (within, behind) = if bend.opens_up {
            (out, inside)
        } else {
            (inside, out)
        };
        let slanted = within > 0.0 && bend.slanted_foot(reach, zone);
        // how far a side's square end comes through the other wall, below 0 where it stays inside: less than
        // the resolution counts only where the strip can be left out
        let cosine = bend.cot / (1.0 + bend.cot * bend.cot).sqrt();
        let through = within * cosine - behind;
        let through = !alike && through >= if bend.square { 0.0 } else { zone };
        // the two walls of a bend that hang together another way would end in each other
        let ring = rings.contains(&bend.edge);
        let whole = alike && !slanted && !ring && !bends_on(body, &bend, budget, cx.stop)?;
        let strips = if whole {
            None
        } else {
            let without = slanted || through || ring;
            Some(Strips::of(body, &bend, reach, without).ok_or_else(|| corner(&bend))?)
        };
        let least = (strips.as_ref()).map_or_else(|| square_ends(&bend, reach), |s| s.least);
        if short(body, &bend, least, budget, cx.stop)? {
            return Err(corner(&bend));
        }
        all.push((bend, strips));
    }
    let (first, _) = all.first().ok_or_else(defect)?;
    let mut made: Option<Done<Thickened>> = None;
    for bend in &all {
        let next = mitred(body, bend, made.is_none(), (how, join), budget, nested, cx);
        let next = next.map_err(|e| at_corner(e, &bend.0))?;
        made = Some(match made {
            None => next,
            Some(so_far) => {
                joined(so_far, next, budget, nested, cx).map_err(|e| at_corner(e, &bend.0))?
            }
        });
    }
    let mut made = made.ok_or_else(defect)?;
    for side in &sides {
        let next = notched(body, side, &all, (how, join), budget, nested, cx)?;
        made = joined(made, next, budget, nested, cx).map_err(|e| at_corner(e, first))?;
    }
    say_inside(body, &sides, reach, &mut made, budget, cx.stop)?;
    made.report = made.report.plus_work(budget.used().saturating_sub(*nested));
    made.settle(cx.scratch, mark);
    Ok(made)
}

/// How wide the strips beside a bend's edge are, where its own solid is not made of the whole walls.
struct Strips {
    /// The strip the bend's own solid is made of: past its mitre and past `left_out`. Its square ends
    /// are inside the walls' own solids, however the walls end farther off.
    kept: f64,
    /// The strip a side is made without, wider than the mitre and than the other side's square end reaches,
    /// where that end would come through or fill what a slanted foot leaves open (module docs).
    left_out: Option<f64>,
    /// How far from the edge the walls must go.
    least: f64,
}

impl Strips {
    /// `None` where the bend is not built so: a face of it is no plane, so that the angle
    /// between the walls is not one, or a strip is left out and the rim that turns away is not square to the
    /// edge: there would be a gap above that rim.
    fn of(body: &Brep, bend: &Uneven, reach: f64, without: bool) -> Option<Self> {
        let flat = |&f: &FaceId| {
            body.face(f)
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
        };
        if !bend.faces.iter().all(flat) || (without && !bend.square) {
            return None;
        }
        let mitre = bend.mitre(reach);
        Some(Self {
            kept: KEPT * mitre,
            left_out: without.then_some(1.125 * mitre),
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
/// such, thickened: an edit of the sheet. The `first` part has what the sheet says of the whole.
#[allow(clippy::too_many_arguments)]
fn mitred(
    body: &Brep,
    (bend, strips): &(Uneven, Option<Strips>),
    first: bool,
    (how, join): (Thicken, Join),
    budget: &mut Budget,
    nested: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Done<Thickened>, OffsetError> {
    let mut pair = Part::default();
    pair.faces.extend(bend.faces);
    let (sheet, so_far) = if first {
        let (sheet, taken) = without_others(body, &pair, budget, cx)?;
        (sheet, Some(taken))
    } else {
        (copied(body, &pair, budget, cx)?, None)
    };
    let mut left = Cut { sheet, so_far };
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

/// The part `side` of the sheet, without the strip beside a bend it ends at where one is left out, thickened.
fn notched(
    body: &Brep,
    side: &Part,
    bends: &[(Uneven, Option<Strips>)],
    (how, join): (Thicken, Join),
    budget: &mut Budget,
    nested: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Done<Thickened>, OffsetError> {
    let sheet = copied(body, side, budget, cx)?;
    let mut left = Cut {
        sheet,
        so_far: None,
    };
    let mut cut_at = None;
    for (bend, strips) in bends {
        pay(1, budget, cx.stop)?;
        let Some(wide) = strips.as_ref().and_then(|s| s.left_out) else {
            continue;
        };
        for f in bend.faces {
            if !side.faces.contains(&f) {
                continue;
            }
            let mut planes = vec![beside(body, bend, f, wide)?];
            planes.extend(bend.cuts.iter().filter(|(g, _)| *g == f).map(|&(_, p)| p));
            (left.cut(f, &planes, bend.edge, false, budget, nested, cx))
                .map_err(|e| at_corner(e, bend))?;
            cut_at = Some(bend);
        }
    }
    let made = left.thickened(how, join, budget, nested, cx);
    made.map_err(|e| match cut_at {
        Some(bend) => at_corner(e, bend),
        None => e,
    })
}

/// A part of the sheet as it is cut, and what became of the sheet's own.
struct Cut {
    sheet: Brep,
    so_far: Option<Changes>,
}

impl Cut {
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
        pay(self.sheet.face_slots(), budget, cx.stop)?;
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
            cut.body.face_slots() + cut.body.edge_slots(),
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
        if !keep {
            // The planes cut the wall from side to side. What is left of it is one face again, and the edges
            // round it whole, so that the next bend's strip goes all along that bend.
            pay(slots(&cut.body), budget, cx.stop)?;
            let across = |e: &Edge<'_>| {
                let origins = cut.changes.edges.origins(e.id());
                origins.is_some_and(|o| !o.iter().any(|o| matches!(o, Origin::Edge(_))))
            };
            let lines = cut.body.edges().filter(|e| !across(e));
            let kept = lines.map(Edge::id).filter(|&e| draft.edge(e).is_some());
            let kept: BTreeSet<EdgeId> = kept.collect();
            let ends = self.sheet.vertices().map(Vertex::id);
            let ends: BTreeSet<VertexId> = ends.filter(|&v| draft.vertex(v).is_some()).collect();
            (draft.heal_but_at(&kept, &ends, cx.doc)).map_err(|_| defect())?;
        }
        let (left, taken) = draft
            .finish(cx.doc)
            .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
        pay(entries(&cut.changes) + entries(&taken), budget, cx.stop)?;
        let taken = without_planes(cut.changes).then(taken, &left, |o| o);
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

/// `changes`, a cut's, without the planes it was made by: they are nothing of the caller's. What a plane
/// alone made is of no entity.
fn without_planes(mut changes: Changes) -> Changes {
    fn of<I>(kind: &mut EntityChanges<I>) {
        let ours = |o: &Origin| !matches!(o, Origin::Operand(..));
        for (_, origins) in &mut kind.created {
            if !origins.iter().all(ours) {
                let mut left: Vec<Origin> = origins.iter().copied().filter(ours).collect();
                if left.is_empty() {
                    left.push(Origin::Free);
                }
                *origins = Origins::new(left);
            }
        }
        for m in &mut kind.merged {
            m.taken.retain(ours);
        }
        kind.coincident.clear();
    }
    of(&mut changes.faces);
    of(&mut changes.edges);
    of(&mut changes.vertices);
    changes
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
        if ends.iter().any(|&d| d <= zone) || straight(e, &mut |n| pay(n, budget, stop))? {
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

/// Whether `e` is straight, however its curve is written: each control point is paid for before it is read.
fn straight(e: Edge<'_>, ask: &mut Ask<'_>) -> Result<bool, OffsetError> {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(false);
    };
    let line = curve.line_within_paid(*interval, SQUARE, || ask(1))?;
    Ok(line.is_some())
}

/// The faces at the edge `e` of `sheet`.
fn at_edge(sheet: &Brep, e: EdgeId) -> Vec<FaceId> {
    let fins = sheet.edge(e).map(|e| e.fins().map(|f| f.face).collect());
    fins.unwrap_or_default()
}

/// Asked for so many units, and for the stop, before what they are for is read.
type Ask<'a> = dyn FnMut(usize) -> Result<(), OffsetError> + 'a;

/// The sheet's uneven bends. The vertices' slots, freed ones too, are asked for in blocks, and each edge at a
/// vertex before it is read.
pub(crate) fn found(body: &Brep, ask: &mut Ask<'_>) -> Result<Vec<Uneven>, OffsetError> {
    let zone = body.resolution().zone().mm();
    let mut found: BTreeMap<EdgeId, Uneven> = BTreeMap::new();
    for v in body.vertices_by(&mut *ask)? {
        let Some(mut bend) = ended(v, zone, ask)? else {
            continue;
        };
        match found.entry(bend.edge) {
            Entry::Occupied(mut other) => {
                let other = other.get_mut();
                other.cuts.append(&mut bend.cuts);
                other.square &= bend.square;
                // at neither end do both walls end
                other.foot = Foot::default();
            }
            Entry::Vacant(none) => {
                bend.foot = foot(body, &bend, ask)?;
                none.insert(bend);
            }
        }
    }
    Ok(found.into_values().collect())
}

/// How the edges of the walls of `bend` leave its other end.
fn foot(body: &Brep, bend: &Uneven, ask: &mut Ask<'_>) -> Result<Foot, OffsetError> {
    let ends = body.edge(bend.edge).ok_or_else(defect)?.ends();
    let end = ends.into_iter().find(|&v| v != bend.at);
    let end = end.and_then(|v| body.vertex(v)).ok_or_else(defect)?;
    let on = bend.line.1;
    let mut foot = Foot::default();
    for e in end.edges() {
        ask(1)?;
        if e.id() == bend.edge {
            continue;
        }
        if straight(e, ask)? {
            let slope = leaving(e, end).map_or(1.0, |(t, _)| t.dot(on).abs());
            foot.slope = foot.slope.max(slope);
        } else {
            foot.off = foot.off.max(off_level(e, end, on));
        }
    }
    Ok(foot)
}

/// How far the curve `e` goes, at most, from the plane through `v` square to `on`.
fn off_level(e: Edge<'_>, v: Vertex<'_>, on: Vec3) -> f64 {
    e.curve_box().map_or(f64::INFINITY, |b| {
        let half = (b.max() - b.min()) / 2.0;
        let spread = (on.x * half.x).abs() + (on.y * half.y).abs() + (on.z * half.z).abs();
        spread + (b.min() + half - v.point()).dot(on).abs()
    })
}

/// The uneven bend that ends at `v`, with the plane the wall that goes on there is cut by. `None`
/// where no such bend does, or more is there than the two rims and a seam the wall goes on over.
fn ended(v: Vertex<'_>, zone: f64, ask: &mut Ask<'_>) -> Result<Option<Uneven>, OffsetError> {
    let mut inner = Vec::new();
    let mut rims = Vec::new();
    for e in v.edges() {
        ask(1)?;
        let mut fins = e.fins().map(|f| f.face);
        match (fins.next(), fins.next(), fins.next()) {
            (Some(a), Some(b), None) if a != b => inner.push((e, [a, b])),
            (Some(a), None, _) => rims.push((e, a)),
            _ => return Ok(None),
        }
        // the bend, a seam and the two rims are all there may be
        if inner.len() > 2 || rims.len() > 2 {
            return Ok(None);
        }
    }
    let &[one, other] = rims.as_slice() else {
        return Ok(None);
    };
    let two = [one, other];
    let lines = [straight(one.0, ask)?, straight(other.0, ask)?];
    let as_bend = |bend, seam| ended_at(v, bend, (two, lines), seam, zone);
    Ok(match *inner.as_slice() {
        [bend] => as_bend(bend, None),
        [a, b] => as_bend(a, Some(b)).or_else(|| as_bend(b, Some(a))),
        _ => None,
    })
}

/// [`ended`] with the bend the edge `e` of `faces`, and `seam` the other edge of two faces there.
fn ended_at(
    v: Vertex<'_>,
    (e, faces): (Edge<'_>, [FaceId; 2]),
    ([one, other], [line, other_line]): ([(Edge<'_>, FaceId); 2], [bool; 2]),
    seam: Option<(Edge<'_>, [FaceId; 2])>,
    zone: f64,
) -> Option<Uneven> {
    // on along the edge, past its end
    let (back, _) = leaving(e, v)?;
    let on = -back;
    // `None` for a straight rim that leans off the line by less than an angle seen as a crease
    let runs_on = |rim: Edge<'_>, line: bool| {
        let (t, _) = leaving(rim, v)?;
        if apart(t, on) > SMOOTH_ANGLE {
            return Some(false);
        }
        let far = [rim.start(), rim.end()].map(|p| (p.point() - v.point()).cross(on).length());
        (!line || far.iter().all(|&d| d < zone)).then_some(true)
    };
    let (goes, ends, ends_line) = match (runs_on(one.0, line)?, runs_on(other.0, other_line)?) {
        (true, false) => (one, other, other_line),
        (false, true) => (other, one, line),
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
    if !ends_line && off_level(ends.0, v, on) > SQUARE {
        return None;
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
        at: v.id(),
        faces,
        cuts,
        line: (v.point(), on),
        into: faces.map(of),
        cot,
        opens_up: normal.dot(beside) > 0.0,
        square: along.abs() <= SQUARE,
        foot: Foot::default(),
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

/// What the sheet is with its uneven `bends` apart, by the lowest face, and the edges of those whose two faces
/// are still in one part: a ring of walls with one such bend.
fn sides(
    body: &Brep,
    bends: &[Uneven],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Part>, BTreeSet<EdgeId>), OffsetError> {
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
    pay(bends.len(), budget, stop)?;
    let rings = bends.iter().filter(|b| one(b.faces[0]) == one(b.faces[1]));
    let rings: BTreeSet<EdgeId> = rings.map(|b| b.edge).collect();
    let mut parts: BTreeMap<usize, Part> = BTreeMap::new();
    for f in body.faces() {
        parts.entry(one(f.id())).or_default().faces.insert(f.id());
    }
    let mut parts: Vec<Part> = parts.into_values().collect();
    parts.sort_by_key(|p| p.faces.first().copied());
    Ok((parts, rings))
}

#[cfg(test)]
mod reading {
    #![allow(clippy::unwrap_used)]

    use scx_brep::op::PlainCx;
    use scx_brep::{Document, EntityKind};
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    use scx_stitch::{Want, stitch};

    use super::*;

    /// A flat face with the corners `at`, upright on the line through the origin at `deg`, or level.
    fn face(deg: Option<f64>, at: &[[f64; 2]], doc: Document) -> Brep {
        let on = deg.map_or(Frame::WORLD, |deg| {
            let (y, x) = fmath::sin_cos(deg.to_radians());
            Frame::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(y, -x, 0.0),
                Vec3::new(x, y, 0.0),
            )
            .unwrap()
        });
        let next = at.iter().skip(1).chain(at.first());
        let sides = at
            .iter()
            .zip(next)
            .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])));
        let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
        scx_make::sheet(&[region], &on, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    fn sewn(faces: &[Brep], doc: Document) -> Brep {
        let faces: Vec<&Brep> = faces.iter().collect();
        stitch(&faces, Want::Sheets, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .done
            .body
    }

    /// What is asked for on the way, one by one, and how many bends are found.
    fn asked(body: &Brep) -> (Vec<usize>, usize) {
        let mut asks = Vec::new();
        let bends = found(body, &mut |n| {
            asks.push(n);
            Ok(())
        });
        (asks, bends.unwrap().len())
    }

    /// Two walls of different heights, one of them with `gap` freed vertices behind it, and a fan of 40
    /// triangles round one point: a unit for 16 slots and one for each edge read, never more at once. At the
    /// fan's middle three edges are enough. A stop or a grant that ends at any of the units ends the reading
    /// there.
    #[test]
    fn each_read_is_asked_for_before_it_is_done() {
        let doc = Document::default();
        let wall = |deg, long, high| {
            face(
                Some(deg),
                &[[0.0, 0.0], [long, 0.0], [long, high], [0.0, high]],
                doc,
            )
        };
        let bend = sewn(&[wall(0.0, 20.0, 10.0), wall(90.0, 15.0, 6.0)], doc);
        let mut draft = bend.edit();
        draft.skip(EntityKind::Vertex, 65_536).unwrap();
        let far = draft.finish(&doc).unwrap().0;
        let round = |i: u32| {
            let (y, x) = fmath::sin_cos(f64::from(i % 40) * core::f64::consts::TAU / 40.0);
            [10.0 * x, 10.0 * y]
        };
        let fan: Vec<Brep> = (0..40)
            .map(|i| face(None, &[[0.0, 0.0], round(i), round(i + 1)], doc))
            .collect();
        let fan = sewn(&fan, doc);
        let most = fan.vertices().map(|v| v.edges().count()).max();
        assert_eq!((most, fan.vertices().len()), (Some(40), 41));

        let (near, bends) = asked(&bend);
        assert_eq!(bends, 1);
        let (behind, bends) = asked(&far);
        assert_eq!((bends, behind.len() - near.len()), (1, 4096));
        // three blocks of slots, three edges at each of 40 points on the rim and at the middle
        assert_eq!(asked(&fan), (vec![1; 3 + 41 * 3], 0));
        for (body, asks) in [(&bend, near), (&far, behind), (&fan, vec![1; 126])] {
            assert!(asks.iter().all(|&n| n == 1));
            for last in (0..asks.len()).step_by(asks.len().div_ceil(50)) {
                let (stop, mut done) = (Stop::new(), 0);
                let mut budget = Budget::unlimited();
                let ended = found(body, &mut |n| {
                    if done == last {
                        stop.set();
                    }
                    done += 1;
                    pay(n, &mut budget, &stop)
                });
                assert!(matches!(ended, Err(OffsetError::Stopped)));
                assert_eq!((done, budget.used()), (last + 1, last as u64));
                let mut short = Budget::new(last as u64);
                let ended = found(body, &mut |n| pay(n, &mut short, &Stop::new()));
                assert!(matches!(ended, Err(OffsetError::Exhausted)));
            }
        }
    }
}
