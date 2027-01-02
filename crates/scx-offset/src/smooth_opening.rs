// Written for solidcorex. Apache-2.0.
//! The body grown for an outward shell where a closed wall runs smoothly into an open face (#3424).
//!
//! **What is wanted.** The open face stays. The wall beside it keeps its thickness up to the line where the
//! two meet, and ends there square: in the surface of the body's normals along that line (Brett, D195). Beside an open
//! hollow round the wall's offset, run on past the line, would come back to the open face and end there cut slanting, over
//! a part of the opening: that is not taken ([`slanted`], asked before the offset is made). A flat opening beside a wall
//! that bends down to it, a rounded foot, is no case of this module: that wall ends on the opening's plane or square by
//! `scx_local`'s steps, as before.
//!
//! **How.** The body is grown on every face, the open ones too: nothing parts at a smooth edge then. From that is
//! taken what stands on the open faces, their own offsets thickened back by the wall. The sides of that slab run
//! along the normals, so at a smooth edge they are the square end asked for. At a sharp edge the grown open face
//! reaches out to its neighbour's wall and the slab with it, so that wall ends on the open face run on, as in
//! every other shell.
//!
//! **What is asked of the result.** At a sharp edge the slab's side has to lie in the open or in the slab's own
//! end: where the neighbour leans outwards under it (an opening on the small end of a cone) a wedge of the wall
//! would be left beside the slab. A side of the slab at an edge not smooth that is left as a face is that wedge, and
//! the route declines. So it does where anything of a grown open face is left.
//!
//! **Which surfaces.** How the two faces bend across the edge is told for all of it on planes, cylinders, cones, spheres
//! and tori, along their lines, the circles round their axes and a ring's tube circles ([`ending`]). A net counts as
//! one of those where it is proved to be one to the resolution's approximation, its edge where its poles and the surface's
//! axis show it to be such a line or circle ([`runs`]). Any other surface or curve is a risk, a net's tube circle among them: only
//! edges proved harmless let the offset run, any other one ends in the named refusal ([`slanted`]).

use core::f64::consts::PI;
use std::collections::BTreeSet;
use std::collections::btree_map::{BTreeMap, Entry};

use scx_bodyq::{
    BodyqError, BodyqRefusal, Tangency, face_surface, outward_normal, tangent_all_along,
};
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Event, Report, WarningKind};
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, Fin, Origin, Use, UseGeom};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{atan2, cos};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::error::{OffsetDefect, OffsetError};
use crate::features::{came_of, kept};
use crate::join::{Join, Offset, counted, offset_faces_opened};
use crate::sheets::offset_sheets;
use crate::shell::{operands_as, solid_boolean};
use crate::terms::pay;
use crate::thicken::{Thicken, thicken};

/// The steps told to the trace.
const GROW: &str = "smooth opening: every face grown";
const PEEL: &str = "smooth opening: the open faces' slab taken off";

/// The angle two faces may turn from each other all along an edge that counts as smooth, radians: half a degree,
/// the pin's `tangency_tol_degrees`, as in `scx_local`'s steps.
const SMOOTH: f64 = 0.5 * (PI / 180.0);

/// How many comparisons are paid for and made between two looks at the stop.
const BLOCK: usize = 64;

/// `body` with every closed face moved out by `t`, its faces `opened` left where they are and the walls beside
/// them ended square (module docs). `None` where no closed face runs smoothly into an open one, where one does that
/// [`ending`] doesn't tell, or where a step refuses.
///
/// Every search and step is on `budget`. The report says all the work of what was made; where nothing is made it is
/// noted in the scratch.
///
/// The work of a `None` is on `budget` alone: the caller tells it with the next route's, or notes it as in no report.
///
/// # Errors
///
/// [`OffsetError::Stopped`], an exhausted budget and a defect from any step.
// perf: only on an offset already refused, or where one would end slanting: the edges of the open faces are read once, and where one is
// smooth and ends square, an offset, a sheet, a thicken and a Boolean for each group of open faces.
pub(crate) fn grown(
    body: &Brep,
    t: Length,
    opened: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let before = budget.used();
    let made = match peeled(body, t, opened, budget, cx) {
        Err(e) => kept(e),
        made => made,
    };
    let work = budget.used().saturating_sub(before);
    match made {
        Ok(Some(mut made)) => {
            made.report = Report {
                work,
                ..made.report
            };
            Ok(Some(made))
        }
        Ok(None) => Ok(None),
        Err(e) => {
            cx.scratch.note_unreported(work);
            Err(e)
        }
    }
}

/// [`grown`], its work left on `budget` alone.
fn peeled(
    body: &Brep,
    t: Length,
    opened: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    if !all_end_square(body, t.mm(), opened, budget, cx.stop)? {
        return Ok(None);
    }
    cx.trace.event(Event::Phase(GROW));
    pay(budget, cx.stop, body.faces().len())?;
    let asks: Vec<(FaceId, Length)> = body.faces().map(|f| (f.id(), t)).collect();
    let none = BTreeSet::new();
    let whole = |cx: &mut Cx<'_>| {
        let made = offset_faces_opened(body, &asks, &none, Join::Extend, cx)?;
        crate::apex::capped(body, &asks, Join::Extend, made.done, cx)
    };
    let mut made = counted(budget, cx, whole, |d| Some(&d.report))??;
    // each grown open face by the face it was, which has to be whole
    let (mut tops, mut top_of) = (BTreeMap::new(), BTreeMap::new());
    for f in made.body.faces().map(Face::id) {
        pay(budget, cx.stop, 1)?;
        for o in came_of(&made.changes, f) {
            pay(budget, cx.stop, 1)?;
            if let Origin::Face(o) | Origin::Offset(Entity::Face(o)) = o
                && opened.contains(&o)
                && (tops.insert(f, o).is_some_and(|was| was != o)
                    || top_of.insert(o, f).is_some_and(|was| was != f))
            {
                return Ok(None);
            }
        }
    }
    if top_of.len() != opened.len() {
        return Ok(None);
    }
    for group in groups(&made.body, &tops, budget, cx.stop)? {
        cx.trace.event(Event::Phase(PEEL));
        let Some(next) = without_slab(&made.body, t, [&tops, &top_of], &group, budget, cx)? else {
            return Ok(None);
        };
        made = made.then(next);
    }
    Ok(Some(made))
}

/// `grown` less the slab `t` thick under its faces `group`, each of them one of `tops` with the open face it was, `top_of` the other way
/// round; `group` is sorted. The face left at the slab's bottom is the open face. `None` where the slab doesn't take all it should (module docs).
fn without_slab(
    grown: &Brep,
    t: Length,
    [tops, top_of]: [&BTreeMap<FaceId, FaceId>; 2],
    group: &[FaceId],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let asks: Vec<(FaceId, Length)> = group.iter().map(|&f| (f, Length::from_mm(0.0))).collect();
    let aim = grown.resolution().approx().mm();
    let copied = |cx: &mut Cx<'_>| offset_sheets(grown, &asks, aim, cx);
    let sheet = match counted(budget, cx, copied, |s| Some(&s.done.report))? {
        Ok(sheet) => sheet,
        Err(e) => {
            return match e.kind() {
                ErrorKind::Cancelled => Err(OffsetError::Stopped),
                ErrorKind::Exhausted => Err(OffsetError::Exhausted),
                ErrorKind::Defect => Err(OffsetError::Defect(OffsetDefect::Geometry)),
                ErrorKind::Refused | ErrorKind::Unsupported => Ok(None),
            };
        }
    };
    // the open face each face of the sheet stands for
    let mut of: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for (f, s) in group.iter().zip(&sheet.faces) {
        pay(budget, cx.stop, 1)?;
        if let Some(&o) = tops.get(f) {
            of.insert(s.face, o);
        }
    }
    let Some(up) = looks_out(grown, group, &sheet.done.body, &sheet.faces) else {
        return Ok(None);
    };
    let how = if up { Thicken::In(t) } else { Thicken::Out(t) };
    let back = |cx: &mut Cx<'_>| thicken(&sheet.done.body, how, Join::Extend, cx);
    let slab = counted(budget, cx, back, |d| Some(&d.report))??;
    // The sheet's edges at which the grown face runs on smoothly. The sheet is stitched of copies with ids of
    // their own; a copy at the distance 0 has its edges where they were, so each is known by its middle, if no
    // edge that isn't smooth has its middle there too.
    let in_group = |f: FaceId| group.binary_search(&f).is_ok();
    let mut runs: Vec<(Point3, bool)> = Vec::new();
    for u in group
        .iter()
        .filter_map(|&f| grown.face(f))
        .flat_map(Face::uses)
    {
        let e = u.edge();
        pay(budget, cx.stop, 1 + e.fins().len())?;
        let outer = e.fins().any(|f| !in_group(f.face));
        if let Some(at) = middle(e.shape())
            && outer
        {
            runs.push((at, is_smooth(grown, e.id(), budget, cx.stop)?));
        }
    }
    runs.sort_by(|a, b| a.0.x.total_cmp(&b.0.x));
    let zone = grown.resolution().zone().mm();
    let mut smooth = BTreeSet::new();
    for e in sheet.done.body.edges() {
        pay(budget, cx.stop, 1)?;
        let Some(at) = middle(e.shape()) else {
            continue;
        };
        let first = runs.partition_point(|(p, _)| p.x < at.x - zone);
        let last = runs.partition_point(|(p, _)| p.x <= at.x + zone);
        let near = runs.get(first..last).unwrap_or_default();
        if all_smooth_at(at, near.iter(), zone, budget, cx.stop)? {
            smooth.insert(e.id());
        }
    }
    let cut = |cx: &mut Cx<'_>| solid_boolean(grown, &slab.body, BooleanOp::Subtract, cx);
    let made = counted(budget, cx, cut, |d| Some(&d.report))?.map_err(OffsetError::Boolean)?;
    // what is left of the slab's sides, and of the faces it stood under, by any id or piece
    let mut bottoms: BTreeSet<FaceId> = BTreeSet::new();
    for f in made.body.faces().map(Face::id) {
        pay(budget, cx.stop, 1)?;
        for o in came_of(&made.changes, f) {
            pay(budget, cx.stop, 1)?;
            let side = match o {
                Origin::Face(g) if in_group(g) => return Ok(None),
                Origin::Operand(n, Entity::Face(g)) if n.raw() == 0 => {
                    if in_group(g) {
                        return Ok(None);
                    }
                    continue;
                }
                Origin::Operand(_, Entity::Face(side)) => side,
                _ => continue,
            };
            for o in came_of(&slab.changes, side) {
                pay(budget, cx.stop, 1)?;
                match o {
                    Origin::Edge(e) if !smooth.contains(&e) => return Ok(None),
                    Origin::Vertex(_) | Origin::Free => return Ok(None),
                    Origin::Offset(Entity::Face(s)) => bottoms.extend(of.get(&s)),
                    _ => {}
                }
            }
        }
    }
    // every open face is there again
    if bottoms.len() != group.len() {
        return Ok(None);
    }
    let stands_for = |x: Entity| -> Vec<Origin> {
        let Entity::Face(f) = x else {
            return vec![Origin::Free];
        };
        let bottom = came_of(&slab.changes, f).find_map(|o| match o {
            Origin::Offset(Entity::Face(s)) => of.get(&s).copied(),
            _ => None,
        });
        // named as the grown body's face, which the steps before say is the open one's
        let top = bottom.and_then(|o| top_of.get(&o));
        vec![top.map_or(Origin::Free, |&top| Origin::Face(top))]
    };
    let changes = operands_as(made.changes, stands_for);
    let mut report = Report::empty(0);
    // Of the sheet, a body nobody sees, all but that its edges met: they are the grown body's, met again. What a
    // copy owes or had to widen is told.
    let copies = sheet.done.report;
    let told = copies.warnings.into_iter();
    report
        .warnings
        .extend(told.filter(|w| w.kind != WarningKind::Coincident));
    report.raised.extend(copies.raised);
    report.extend(slab.report.kind());
    report.extend(made.report.kind());
    Ok(Some(Done::new(made.body, changes, report)))
}

/// Whether of the middles `row`, each with whether its edge is smooth, some lie within `zone` of `at` and all of those are
/// smooth. [`BLOCK`] of them are paid for and read between two looks at the stop.
fn all_smooth_at<'r>(
    at: Point3,
    mut row: impl ExactSizeIterator<Item = &'r (Point3, bool)>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let mut found = false;
    while row.len() > 0 {
        pay(budget, stop, row.len().min(BLOCK))?;
        for (p, smooth) in row.by_ref().take(BLOCK) {
            if p.distance(at) <= zone {
                if !smooth {
                    return Ok(false);
                }
                found = true;
            }
        }
    }
    Ok(found)
}

/// The point at the middle of an edge's parameters; `None` for one that is a point.
fn middle(e: &EdgeShape) -> Option<Point3> {
    match e {
        EdgeShape::Curve { curve, interval } => {
            Some(curve.point(0.5 * (interval.min() + interval.max())))
        }
        EdgeShape::Collapsed => None,
    }
}

/// Whether the sheet's faces, copies of the faces `group` of `grown`, have their natural normals out of its material.
fn looks_out(
    grown: &Brep,
    group: &[FaceId],
    sheet: &Brep,
    copies: &[crate::sheets::SheetFace],
) -> Option<bool> {
    let (&f, copy) = (group.first()?, copies.first()?);
    let u = grown.face(f)?.uses().next()?;
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        return None;
    };
    let uv = curve.point(0.5 * (interval.min() + interval.max()));
    let out = outward_normal(grown, f, uv).ok()??;
    let copy = sheet.face(copy.face)?;
    // a copy at the distance 0 keeps the surface's own parameters
    let p = grown.face(f)?.surface().point(uv);
    if copy.surface().point(uv).distance(p) > grown.resolution().zone().mm() {
        return None;
    }
    let up = copy.surface().normal(uv, [Approach::Above; 2])?;
    Some(up.dot(out) > 0.0)
}

/// The faces `tops` of `body` in groups that share edges.
fn groups(
    body: &Brep,
    tops: &BTreeMap<FaceId, FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Vec<FaceId>>, OffsetError> {
    let mut seen = BTreeSet::new();
    let mut found = Vec::new();
    for &start in tops.keys() {
        if !seen.insert(start) {
            continue;
        }
        let (mut group, mut stack) = (vec![start], vec![start]);
        while let Some(f) = stack.pop() {
            for u in body.face(f).into_iter().flat_map(Face::uses) {
                for fin in u.edge().fins() {
                    pay(budget, stop, 1)?;
                    if tops.contains_key(&fin.face) && seen.insert(fin.face) {
                        group.push(fin.face);
                        stack.push(fin.face);
                    }
                }
            }
        }
        group.sort();
        found.push(group);
    }
    Ok(found)
}

/// An edge between an open face and a closed one that runs smoothly or isn't shown not to.
struct Beside<'a> {
    /// The open face's use of the edge and the closed one's.
    uses: [Use<'a>; 2],
    /// Proved smooth all along.
    smooth: bool,
}

/// The most uses of a face read one after another to find one, before they are all put in a table.
const WALKED: usize = 64;

/// The uses by edge and sense of the faces of many uses that were asked for one, each face read whole once.
///
/// The body keeps such an index too, but makes it at the first question, of any caller and unpaid. Here every use read is
/// paid for and the stop asked before it, and the price is the same whether the body has made its own or not.
#[derive(Default)]
struct Tables<'a>(BTreeMap<FaceId, BTreeMap<(EdgeId, bool), Use<'a>>>);

impl<'a> Tables<'a> {
    /// The use of `edge` behind its fin `fin`.
    fn use_of(
        &mut self,
        body: &'a Brep,
        edge: EdgeId,
        fin: Fin,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Use<'a>, OffsetError> {
        let key = |u: Use<'_>| (u.edge().id(), u.sense() == Sense::Forward);
        let asked = (edge, fin.sense == Sense::Forward);
        // a finished body has every face and use its edges name
        let none = |entity| {
            let absent = BodyqError::Refused(BodyqRefusal::NoEntity { entity });
            OffsetError::Defect(OffsetDefect::Query(absent))
        };
        pay(budget, stop, 1)?;
        let table = match self.0.entry(fin.face) {
            Entry::Occupied(made) => made.into_mut(),
            Entry::Vacant(new) => {
                let face = body
                    .face(fin.face)
                    .ok_or_else(|| none(Entity::Face(fin.face)))?;
                for u in face.uses().take(WALKED) {
                    pay(budget, stop, 1)?;
                    if key(u) == asked {
                        return Ok(u);
                    }
                }
                let mut table = BTreeMap::new();
                for u in face.uses() {
                    pay(budget, stop, 1)?;
                    table.entry(key(u)).or_insert(u);
                }
                new.insert(table)
            }
        };
        let found = table.get(&asked).copied();
        found.ok_or_else(|| none(Entity::Edge(edge)))
    }
}

/// A point of a face and the normal out of the body there, where they are read.
type Reading = Option<(Point3, Vec3)>;

/// The closed faces' side of an edge.
struct Closed<'a> {
    /// Their uses of it in radial order, a face that meets it twice with both; none where the edge is proved to turn.
    /// Each with its reading at the middle, taken where the edge is not proved smooth.
    uses: Vec<(Use<'a>, Reading)>,
    /// Proved smooth all along.
    smooth: bool,
}

/// Every edge at which one of the `opened` faces may run smoothly into a closed one: all but those proved to turn by more than [`SMOOTH`]
/// at a place, or screened out by [`turns_in_the_middle`]. One that has not just two faces is read as the open face's with each closed
/// one, and never as smooth.
///
/// An edge's closed side is read once, however many open faces meet there, and each use once at its middle; then a unit is paid
/// for each open use with each closed one.
fn smooth_edges<'a>(
    body: &'a Brep,
    opened: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Beside<'a>>, OffsetError> {
    let (mut found, mut tables) = (Vec::new(), Tables::default());
    let mut sides: BTreeMap<EdgeId, Closed<'a>> = BTreeMap::new();
    for &o in opened {
        for open in body.face(o).into_iter().flat_map(Face::uses) {
            pay(budget, stop, 1)?;
            let e = open.edge();
            if matches!(e.shape(), EdgeShape::Collapsed) {
                continue;
            }
            let closed = match sides.entry(e.id()) {
                Entry::Occupied(read) => read.into_mut(),
                Entry::Vacant(new) => {
                    new.insert(closed_side(body, e, opened, &mut tables, budget, stop)?)
                }
            };
            let smooth = closed.smooth;
            let at = if smooth || closed.uses.is_empty() {
                None
            } else {
                middle_of(body, open, budget, stop)?
            };
            for &(wall, there) in &closed.uses {
                pay(budget, stop, 1)?;
                if smooth || !turns_in_the_middle(body, [at, there]) {
                    let uses = [open, wall];
                    found.push(Beside { uses, smooth });
                }
            }
        }
    }
    Ok(found)
}

/// The closed faces' side of the edge `e`: its fins are read once, and only a closed face's is looked up. An edge with none is
/// done by its fins.
fn closed_side<'a>(
    body: &'a Brep,
    e: Edge<'a>,
    opened: &BTreeSet<FaceId>,
    tables: &mut Tables<'a>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Closed<'a>, OffsetError> {
    let (mut fins, mut smooth) = (Vec::new(), false);
    for fin in e.fins() {
        pay(budget, stop, 1)?;
        if !opened.contains(&fin.face) {
            fins.push(fin);
        }
    }
    if !fins.is_empty() && e.fins().len() == 2 {
        match runs_smoothly(body, e.id(), budget, stop)? {
            Some(false) => fins.clear(),
            told => smooth = told.is_some(),
        }
    }
    let mut uses = Vec::new();
    for fin in fins {
        let wall = tables.use_of(body, e.id(), fin, budget, stop)?;
        let at = if smooth {
            None
        } else {
            middle_of(body, wall, budget, stop)?
        };
        uses.push((wall, at));
    }
    Ok(Closed { uses, smooth })
}

/// Whether an open face has an edge smooth to a closed one, and at every such edge the wall ends square here.
fn all_end_square(
    body: &Brep,
    t: f64,
    opened: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let mut any = false;
    for b in smooth_edges(body, opened, budget, stop)? {
        let end = ending(body, &b, t, budget, stop)?;
        if !b.smooth || !matches!(end, Ending::Clear | Ending::RunsOver) {
            return Ok(false);
        }
        any = true;
    }
    Ok(any)
}

/// An open face and the closed one beside it whose wall, `t` thick outward, the offset would run on over the opening and
/// cut slanting, or may: the first such pair by the open face's id. `None` where there is none.
///
/// An edge that can't be told counts as a risk: only edges proved harmless let the offset run ([`Ending::Clear`],
/// [`Ending::Kept`]), any other one is taken by [`grown`] or ends in the named refusal. A slanted wall is a clean body, which no later
/// check finds.
///
/// # Errors
///
/// [`OffsetError::Stopped`], [`OffsetError::Exhausted`], a defect of a look.
// perf: every outward shell reads its open faces' edges once for smooth ones, and the bends across those.
pub(crate) fn slanted(
    body: &Brep,
    t: Length,
    opened: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[FaceId; 2]>, OffsetError> {
    for b in smooth_edges(body, opened, budget, stop)? {
        match ending(body, &b, t.mm(), budget, stop)? {
            Ending::Clear | Ending::Kept => {}
            Ending::RunsOver | Ending::Fills | Ending::Untold => {
                return Ok(Some(b.uses.map(|u| u.face().id())));
            }
        }
    }
    Ok(None)
}

/// Whether the two faces of the edge `e` are proved to run on into each other all along it.
fn is_smooth(
    body: &Brep,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    Ok(runs_smoothly(body, e, budget, stop)? == Some(true))
}

/// Whether the two faces of the edge `e` run on into each other all along it, or are shown to turn at a place of it; `None` where
/// neither is proved.
fn runs_smoothly(
    body: &Brep,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, OffsetError> {
    pay(budget, stop, 1)?;
    match tangent_all_along(body, e, SMOOTH, budget, stop) {
        Ok(Tangency::Tangent { .. }) => Ok(Some(true)),
        Ok(Tangency::NotTangent { .. }) => Ok(Some(false)),
        Ok(_) => Ok(None),
        Err(e) => not_read(e).map(|()| None),
    }
}

/// Whether the normals out of two faces, each read at the middle of its own use of an edge ([`middle_of`]), lie more than a degree
/// apart at one place.
///
/// A numerical screen, no proof: two readings to rounding, at one place only where both images run along the edge alike (else it says
/// no, and the edge stays a risk). Asked where [`tangent_all_along`] tells nothing, so that an edge plainly sharp isn't refused.
fn turns_in_the_middle(body: &Brep, read: [Reading; 2]) -> bool {
    let [Some(a), Some(b)] = read else {
        return false;
    };
    let same = a.0.distance(b.0) <= body.resolution().zone().mm();
    same && atan2(a.1.cross(b.1).length(), a.1.dot(b.1)) > 2.0 * SMOOTH
}

/// The point of a face at the middle of its use `on` of an edge, and the normal out of the body there.
fn middle_of(
    body: &Brep,
    on: Use<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Reading, OffsetError> {
    pay(budget, stop, 2)?;
    let UseGeom::Pcurve { curve, interval } = on.geom() else {
        return Ok(None);
    };
    let uv = curve.point(0.5 * (interval.min() + interval.max()));
    match outward_normal(body, on.face().id(), uv) {
        Ok(out) => Ok(out.map(|out| (on.face().surface().point(uv), out))),
        Err(e) => not_read(e).map(|()| None),
    }
}

/// A look's refusal as nothing found; its stop, spent budget and defect as such.
fn not_read(e: BodyqError) -> Result<(), OffsetError> {
    match e.kind() {
        ErrorKind::Refused | ErrorKind::Unsupported => Ok(()),
        ErrorKind::Exhausted => Err(OffsetError::Exhausted),
        ErrorKind::Cancelled => Err(OffsetError::Stopped),
        ErrorKind::Defect => Err(OffsetError::Defect(OffsetDefect::Query(e))),
    }
}

/// Where a wall that ends square would end by the offset alone.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Ending {
    /// Its offset, run on, stays clear of the open face.
    Clear,
    /// As `Clear`, and [`grown`] doesn't make this one: the wall fills a hollow round, or the open face is flat and the wall ends on its plane
    /// or square by `scx_local`'s steps.
    Kept,
    /// It comes back to the open face, over a part of it.
    RunsOver,
    /// As `RunsOver`, with a wall no thinner than the open hollow round's radius: the grown round is gone, and
    /// [`grown`] doesn't make this one.
    Fills,
    /// Not shown to be any of these: it may run over.
    Untold,
}

/// How the wall on the closed face of `b`, grown by `t`, ends at its edge with the open one.
///
/// Across the edge both faces have the same normal there and bend from it by their curvatures. The wall's offset
/// starts `t` above the open face, so it stays above where it bends up at least as much. A ball's and a ring's
/// wall is not run on past its own end beside a curved open face (the pin's `opening_crossing` runs only planes, cones and
/// cylinders on), so it stays clear, and beside a flat one a wall is ended by `scx_local`'s steps: both whatever the edge is.
///
/// All of the edge is told, not places of it: on each face it is a line of the face, a circle round the face's axis or a
/// ring's tube circle ([`Way`]). Round an axis the bend is one. Along a line each face's radius, signed, is linear, and so is
/// what is asked: with `R` for the open face's and `W` for the wall's it is `R >= W - t` where both bend one way, and told by
/// the signs, which stay, where not. The two ends tell it. Along a tube circle the ring's bend has a [`Bend`]
/// of its own, exact, and a wall that is run on has none there.
///
/// Where the edge is none of these on a face, that face may bend across it as it does anywhere in any direction ([`widest`]):
/// clear if it is even so, as a round that bends away beside a plane, or where both are one surface, else [`Ending::Untold`].
///
/// The two faces turn from each other by up to half a degree at an edge that counts as smooth; that is not in the bends.
fn ending(
    body: &Brep,
    b: &Beside<'_>,
    t: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Ending, OffsetError> {
    let [open, wall] = b.uses;
    let opening = form(body, open.face().id(), budget, stop)?;
    let closed = form(body, wall.face().id(), budget, stop)?;
    let kind = |s: &Option<Surface>| s.as_ref().and_then(Kind::of);
    let harmless = kind(&opening) == Some(Kind::Flat) || kind(&closed) == Some(Kind::Bent);
    let or_untold = if harmless {
        Ending::Kept
    } else {
        Ending::Untold
    };
    let (Some(opening), Some(closed)) = (opening, closed) else {
        return Ok(or_untold);
    };
    let told = (
        bends(body, open, &opening, budget, stop)?,
        bends(body, wall, &closed, budget, stop)?,
    );
    let (Some(o), Some(w)) = told else {
        // one surface on both sides bends by one bend, whichever way the edge runs, and its offset is clear of it
        if b.smooth && opening == closed {
            return Ok(Ending::Clear);
        }
        let any = (
            widest(body, open, &opening, budget, stop)?,
            widest(body, wall, &closed, budget, stop)?,
        );
        return Ok(match any {
            (Some(o), Some(w)) if stays_clear(o, w, t) => Ending::Kept,
            _ => or_untold,
        });
    };
    let (Some(opening), Some(closed)) = (Kind::of(&opening), Kind::of(&closed)) else {
        return Ok(or_untold);
    };
    let mut found = Ending::Clear;
    for (o, w) in o.into_iter().zip(w) {
        let left = 1.0 - w.most * t;
        // both read to rounding
        let slack = 1e-9 * (o.most.abs() + w.most.abs());
        if left <= 0.0 {
            // the wall fills its own hollow round: nothing of it is run on over a face that doesn't bend up
            return Ok(if o.most <= slack {
                Ending::Kept
            } else {
                or_untold
            });
        }
        if opening == Kind::Flat && w.least < -slack {
            return Ok(Ending::Kept);
        }
        let fills = o.most * t >= 1.0 - 1e-9;
        if closed != Kind::Bent && o.most > w.most / left + slack {
            found = if fills || found == Ending::Fills {
                Ending::Fills
            } else {
                Ending::RunsOver
            };
        } else if fills {
            return Ok(or_untold);
        }
    }
    Ok(found)
}

/// Whether the offset by `t` of a wall that bends by `w` stays clear of an open face that bends by `o`, each anywhere in its stretch.
fn stays_clear(o: Bend, w: Bend, t: f64) -> bool {
    if w.most * t >= 1.0 {
        return o.most <= 0.0;
    }
    // the offset's bend grows with the wall's, from -1/t on
    let least = if w.least.is_finite() {
        w.least / (1.0 - w.least * t)
    } else {
        -1.0 / t
    };
    o.most <= least
}

/// The least and the most the face of the use `on`, of the shape `form`, bends anywhere in any direction. `None` where its outside isn't told.
fn widest(
    body: &Brep,
    on: Use<'_>,
    form: &Surface,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Bend>, OffsetError> {
    let Some((p, out)) = middle_of(body, on, budget, stop)? else {
        return Ok(None);
    };
    Ok(outside(form, p, out).and_then(|sign| anywhere(form, sign)))
}

/// [`widest`] of the shape alone, `sign` as [`outside`] gives it.
fn anywhere(form: &Surface, sign: f64) -> Option<Bend> {
    let round = match form {
        Surface::Plane(_) => [0.0, 0.0],
        Surface::Sphere(s) => [1.0 / s.radius().mm(); 2],
        Surface::Cylinder(c) => [0.0, 1.0 / c.radius().mm()],
        // without bound towards the apex
        Surface::Cone(_) => [0.0, f64::INFINITY],
        Surface::Torus(c) => {
            let (major, minor) = (c.major().mm(), c.minor().mm());
            let inner = if major > minor {
                -1.0 / (major - minor)
            } else {
                f64::NEG_INFINITY
            };
            [inner, (1.0 / minor).max(1.0 / (major + minor))]
        }
        _ => return None,
    };
    let [a, b] = round.map(|x| sign * x);
    Some(Bend {
        least: a.min(b),
        most: a.max(b),
    })
}

/// Minus where the outside of the shape `form` itself, away from its axis, centre or tube's middle, is the body's, whose normal at `p` is `out`,
/// else plus. Any for a plane; `None` where the two are square to each other, or the shape isn't one of those told.
fn outside(form: &Surface, p: Point3, out: Vec3) -> Option<f64> {
    let from = |frame: &Frame| {
        let (d, z) = (p - frame.origin(), frame.z().as_vec());
        d - z * d.dot(z)
    };
    let away = match form {
        Surface::Plane(_) => return Some(1.0),
        Surface::Sphere(s) => p - s.frame().origin(),
        Surface::Cylinder(c) => from(c.frame()),
        Surface::Cone(c) => from(c.frame()),
        Surface::Torus(c) => {
            let away = from(c.frame());
            let ray = (away.length() > 0.0).then(|| away / away.length())?;
            p - (c.frame().origin() + ray * c.major().mm())
        }
        _ => return None,
    };
    let turned = away.dot(out);
    (turned.abs() > 1e-6 * away.length()).then(|| -turned.signum())
}

/// What a surface is to a wall that ends beside it or on it ([`ending`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    /// A plane.
    Flat,
    /// A cylinder or a cone.
    Straight,
    /// A ball or a ring.
    Bent,
}

impl Kind {
    fn of(s: &Surface) -> Option<Self> {
        match s {
            Surface::Plane(_) => Some(Self::Flat),
            Surface::Cylinder(_) | Surface::Cone(_) => Some(Self::Straight),
            Surface::Sphere(_) | Surface::Torus(_) => Some(Self::Bent),
            _ => None,
        }
    }
}

/// The surface of the face `f`, a net's as the shape it is proved to be to the resolution's approximation. The bends are
/// read off that shape: how near a net lies says nothing of how the net itself bends.
fn form(
    body: &Brep,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Surface>, OffsetError> {
    let Some(own) = body.face(f).map(Face::surface) else {
        return Ok(None);
    };
    let Surface::Nurbs(_) = own else {
        return Ok(Some(own.clone()));
    };
    let Some(acc) = Accuracy::new(body.resolution().approx()) else {
        return Ok(None);
    };
    let read = face_surface(body, f).and_then(|s| s.recognized(acc, budget, stop));
    match read {
        Ok(read) => Ok(read.filter(|r| r.owed.is_empty()).map(|r| r.surface)),
        Err(e) => not_read(e).map(|()| None),
    }
}

/// How a face bends across a stretch of its edge: one over the radius, plus where it bends to its outside.
#[derive(Debug, Clone, Copy)]
struct Bend {
    least: f64,
    most: f64,
}

impl Bend {
    const fn one(b: f64) -> Self {
        Self { least: b, most: b }
    }
}

/// What an edge is on a face with an axis.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Way {
    /// A line.
    Line,
    /// In a plane square to the axis: a circle round it.
    Round,
    /// A ring's tube circle, an arc by its own angle.
    Tube,
}

/// What `curve` over `over` is on a face with the axis `z` through `at`, to `zone`; `None` where it isn't shown to be one of
/// them. An ellipse is one round the axis where its axes are equal and its centre lies there, both to `zone`. A line and a net are told by [`runs`], a net by all its poles: the weights are positive, so they hold all of it
/// between its knots, and one used past those is not told.
fn way(
    curve: &Curve,
    over: Extent1d,
    (at, z): (Point3, Vec3),
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Way>, OffsetError> {
    let places = || [over.min(), over.mid(), over.max()].map(|s| curve.point(s));
    Ok(match curve {
        Curve::Line(_) => runs(places(), places().into_iter(), (at, z), zone),
        Curve::Circle(c) => {
            let n = c.frame().z().as_vec();
            let off = c.frame().origin() - at;
            if n.cross(z).length() <= 1e-9 {
                Some(Way::Round)
            } else {
                (n.dot(z).abs() <= 1e-9 && off.dot(n).abs() <= zone).then_some(Way::Tube)
            }
        }
        // round to the resolution, by its axes
        Curve::Ellipse(c) => {
            let (n, off) = (c.frame().z().as_vec(), c.frame().origin() - at);
            let on_axis = (off - z * off.dot(z)).length() <= zone;
            let round = (c.semi_x().mm() - c.semi_y().mm()).abs() <= zone;
            (n.cross(z).length() <= 1e-9 && on_axis && round).then_some(Way::Round)
        }
        Curve::Nurbs(n) => {
            if !over.is_contained_by(&n.domain(), 0.0) {
                return Ok(None);
            }
            let poles = n.points();
            pay(budget, stop, poles.len())?;
            let poles = poles.iter().map(|p| Point3::new(p[0], p[1], p[2]));
            runs(places(), poles, (at, z), zone)
        }
        _ => None,
    })
}

/// What an edge on a face round the axis `z` through `at` is, by its two ends with its middle between them and the `poles`
/// that hold it: a line of the face, which lies in a plane through the axis, or a circle round the axis, which is level and has
/// its three places equally far from the axis. Which one is asked of the axis, not of how straight the edge is: a short arc
/// round it is as straight as a line. `None` for any other, and for one too short to have a direction to `zone`.
fn runs(
    [a, mid, b]: [Point3; 3],
    mut poles: impl Iterator<Item = Point3> + Clone,
    (at, z): (Point3, Vec3),
    zone: f64,
) -> Option<Way> {
    let (run, far) = (b - a, 4.0 * zone);
    let long = run.length();
    if long.max(a.distance(mid)) <= far {
        return None;
    }
    let from = |p: Point3| (p - at) - z * (p - at).dot(z);
    let (from_a, from_b) = (from(a), from(b));
    let radius = from_a.length();
    // how far `b` is from the half plane of the axis that holds `a`
    let round = if from_a.dot(from_b) > 0.0 {
        from_a.cross(from_b).length() / radius
    } else {
        (from_b - from_a).length()
    };
    if long > far && round <= zone {
        let mut before = f64::NEG_INFINITY;
        // in order along the line, so that the curve doesn't turn back on it
        let straight = poles.all(|p| {
            let along = (p - a).dot(run) / long;
            let on = (p - a).cross(run).length() <= zone * long && along >= before - zone;
            before = before.max(along);
            on
        });
        return straight.then_some(Way::Line);
    }
    let as_far = |p: Point3| (from(p).length() - radius).abs() <= zone;
    let level = as_far(mid) && as_far(b) && poles.all(|p| (p - a).dot(z).abs() <= zone);
    level.then_some(Way::Round)
}

/// How the face of the use `on`, of the shape `form`, bends across the edge, at the edge's two ends in turn: one stretch each, which
/// together tell the whole edge ([`ending`]). `None` where the edge isn't a [`Way`] of the shape.
fn bends(
    body: &Brep,
    on: Use<'_>,
    form: &Surface,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Bend; 2]>, OffsetError> {
    let EdgeShape::Curve { curve, interval } = on.edge().shape() else {
        return Ok(None);
    };
    let Some((p, out)) = middle_of(body, on, budget, stop)? else {
        return Ok(None);
    };
    let zone = body.resolution().zone().mm();
    let sign = outside(form, p, out);
    let axis = |frame: &Frame| (frame.origin(), frame.z().as_vec());
    // from the axis square to it
    let from = |(at, z): (Point3, Vec3), p: Point3| (p - at) - z * (p - at).dot(z);
    let both = |b: f64| Some([Bend::one(b); 2]);
    let ends = [interval.min(), interval.max()].map(|s| curve.point(s));
    Ok(match form {
        Surface::Plane(_) => both(0.0),
        Surface::Sphere(s) => sign.and_then(|sign| both(sign / s.radius().mm())),
        Surface::Cylinder(c) => {
            let axis = axis(c.frame());
            match way(curve, *interval, axis, zone, budget, stop)? {
                Some(Way::Line) => sign.and_then(|sign| both(sign / c.radius().mm())),
                Some(Way::Round) => both(0.0),
                _ => None,
            }
        }
        Surface::Cone(c) => {
            let axis = axis(c.frame());
            match way(curve, *interval, axis, zone, budget, stop)? {
                Some(Way::Line) => sign.and_then(|sign| {
                    let radii = ends.map(|p| from(axis, p).length());
                    // none at the apex
                    (radii[0].min(radii[1]) > zone)
                        .then(|| radii.map(|r| Bend::one(sign * cos(c.half_angle()) / r)))
                }),
                // on one all but flat a level edge need not keep its distance from the axis
                Some(Way::Round) if cos(c.half_angle()) > 1e-3 => both(0.0),
                _ => None,
            }
        }
        Surface::Torus(c) => {
            let (at, z) = axis(c.frame());
            let (major, minor) = (c.major().mm(), c.minor().mm());
            let away = from((at, z), p);
            let Some(ray) = (away.length() > zone).then(|| away / away.length()) else {
                return Ok(None);
            };
            // the tube's angle at a place of it, 0 on the ring's outside
            let angle = |p: Point3| atan2((p - at).dot(z), (p - at).dot(ray) - major);
            let Some(sign) = sign else {
                return Ok(None);
            };
            match way(curve, *interval, (at, z), zone, budget, stop)? {
                Some(Way::Round) => both(sign / minor),
                Some(Way::Tube) if major - minor > zone => {
                    let [least, most] = cosines(angle(p), 0.5 * interval.length());
                    let bend = |c: f64| c / (major + minor * c);
                    let (a, b) = (sign * bend(least), sign * bend(most));
                    Some(
                        [Bend {
                            least: a.min(b),
                            most: a.max(b),
                        }; 2],
                    )
                }
                _ => None,
            }
        }
        _ => None,
    })
}

/// The least and the most cosine of the angles no further than `half` from `mid`.
fn cosines(mid: f64, half: f64) -> [f64; 2] {
    // how far `mid` is from the nearest whole turn, and from the nearest half turn past one
    let near = mid.rem_euclid(2.0 * PI);
    let (top, low) = (near.min(2.0 * PI - near), (near - PI).abs());
    let least = if low <= half { -1.0 } else { -cos(low - half) };
    let most = if top <= half { 1.0 } else { cos(top - half) };
    [least, most]
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;
    use std::sync::Arc;

    use scx_brep::op::PlainCx;
    use scx_brep::{
        Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, RegionId, ShellId,
        ShellRecord, VertexRecord,
    };
    use scx_curve::{Circle, Curve, Ellipse, Line};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath::{cos, sin};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_planar::{Region, Segment};
    use scx_surface::{Cone, Cylinder, Plane, Surface, Torus};

    use super::{
        Budget, OffsetError, PI, Point3, Stop, Way, all_smooth_at, anywhere, cosines, slanted,
        smooth_edges, stays_clear, way,
    };
    use crate::terms::payments::stopped_after;

    const ZONE: f64 = 5e-6;

    /// The curve with the poles `p`, the middle one of three weighing `w`, over 0 to 1.
    fn net(p: &[[f64; 3]], w: f64) -> Curve {
        let degree = p.len() - 1;
        let knots = [vec![0.0; p.len()], vec![1.0; p.len()]].concat();
        let knots = KnotVector::new(degree, knots).unwrap();
        let weights = (p.len() == 3).then(|| vec![1.0, w, 1.0]);
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(knots, p.to_vec(), weights).unwrap(),
        ))
    }

    /// What `c` over `from` to `to` is about z.
    fn about_z(c: &Curve, [from, to]: [f64; 2]) -> Option<Way> {
        let axis = (Point3::new(0.0, 0.0, 0.0), Vec3::Z);
        let over = Extent1d::new(from, to).unwrap();
        way(c, over, axis, ZONE, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// An arc round the axis is one however short it is, as a circle and as a net, run either way; so is its chord where the two
    /// are one to the resolution. At a half angle of 0.0005 and radius 10 the middle pole is 2.5e-6 from the chord.
    #[test]
    fn a_short_arc_round_the_axis_is_no_line() {
        let circle = Circle::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap();
        for h in [0.00005, 0.0005, 0.0015, 0.05, 1.0] {
            let (c, s) = (cos(h), sin(h));
            let mut p = [
                [10.0 * c, -10.0 * s, 0.0],
                [10.0 / c, 0.0, 0.0],
                [10.0 * c, 10.0 * s, 0.0],
            ];
            assert_eq!(about_z(&Curve::Circle(circle), [-h, h]), Some(Way::Round));
            for _ in 0..2 {
                assert_eq!(about_z(&net(&p, c), [0.0, 1.0]), Some(Way::Round), "{h}");
                assert_eq!(about_z(&net(&p, c), [0.3, 0.9]), Some(Way::Round), "{h}");
                p.reverse();
            }
        }
        let chord = [[10.0, -0.005, 3.0], [10.0, 0.005, 3.0]];
        assert_eq!(about_z(&net(&chord, 1.0), [0.0, 1.0]), Some(Way::Round));
    }

    /// Lines of a cylinder and of cones, one almost flat, as lines and as nets, either way, long and short. A line across them at
    /// a slant is none, nor is a circle.
    #[test]
    fn a_line_of_the_face_lies_in_a_plane_of_the_axis() {
        for (dr, dz) in [(0.0, 1.0), (0.6, 0.8), (-0.6, 0.8), (1.0, 1e-4)] {
            for long in [5e-5, 0.01, 5.0] {
                let (a, b) = ([10.0, 0.0, 1.0], [10.0 + dr * long, 0.0, 1.0 + dz * long]);
                for [a, b] in [[a, b], [b, a]] {
                    let at = |p: [f64; 3]| Point3::new(p[0], p[1], p[2]);
                    let line = Line::new(at(a), at(b) - at(a)).unwrap();
                    let case = format!("{dr} {dz} {long}");
                    assert_eq!(
                        about_z(&Curve::Line(line), [0.0, 1.0]),
                        Some(Way::Line),
                        "{case}"
                    );
                    let run = net(&[a, b], 1.0);
                    assert_eq!(about_z(&run, [0.0, 1.0]), Some(Way::Line), "{case}");
                }
            }
        }
        let slant = net(&[[10.0, 0.0, 0.0], [10.0, 0.007, 0.007]], 1.0);
        assert_eq!(about_z(&slant, [0.0, 1.0]), None);
    }

    /// A short arc of a ring's tube at its top is level to the resolution, and no circle round the axis.
    #[test]
    fn a_short_arc_of_a_tube_s_top_is_not_round_the_axis() {
        let (h, r) = (0.001, 2.0);
        let (c, s) = (cos(h), sin(h));
        let p = [
            [12.0 - r * s, 0.0, r * c],
            [12.0, 0.0, r / c],
            [12.0 + r * s, 0.0, r * c],
        ];
        assert!(r / c - r * c < ZONE);
        assert_ne!(about_z(&net(&p, c), [0.0, 1.0]), Some(Way::Round));
    }

    /// Past its knots a net runs on where its poles don't hold it: it isn't told there. Nor is an edge too short to have a
    /// direction. The poles are paid for, and a stop is heard.
    #[test]
    fn a_net_past_its_knots_isn_t_told() {
        let (c, s) = (cos(0.3), sin(0.3));
        let p = [
            [10.0 * c, -10.0 * s, 0.0],
            [10.0 / c, 0.0, 0.0],
            [10.0 * c, 10.0 * s, 0.0],
        ];
        let arc = net(&p, c);
        for over in [[-0.1, 1.0], [0.0, 1.1]] {
            assert_eq!(about_z(&arc, over), None);
        }
        assert_eq!(about_z(&arc, [0.5, 0.5 + 1e-7]), None);
        let axis = (Point3::new(0.0, 0.0, 0.0), Vec3::Z);
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let look =
            |grant: u64, stop: &Stop| way(&arc, over, axis, ZONE, &mut Budget::new(grant), stop);
        assert_eq!(look(3, &Stop::new()).unwrap(), Some(Way::Round));
        assert!(matches!(look(2, &Stop::new()), Err(OffsetError::Exhausted)));
        let stop = Stop::new();
        stop.set();
        assert!(matches!(look(3, &stop), Err(OffsetError::Stopped)));
    }

    /// How an edge round the axis is stored.
    #[derive(Clone, Copy, Debug, PartialEq)]
    enum Stored {
        Circle,
        Net,
        /// An ellipse, its second half axis shorter by so much.
        Ellipse(f64),
    }

    /// An ellipse with equal axes, or axes apart by less than the resolution, is round the axis; a longer one isn't told, nor one
    /// beside the axis.
    #[test]
    fn an_ellipse_that_is_a_circle_is_told_as_one() {
        let ellipse = |x: f64, less: f64| {
            let at = Frame::new(Point3::new(x, 0.0, 2.0), Vec3::Z, Vec3::X).unwrap();
            let [a, b] = [10.0, 10.0 - less].map(Length::from_mm);
            Curve::Ellipse(Ellipse::new(at, a, b, Sense::Forward).unwrap())
        };
        for less in [0.0, 1e-8, 4e-6] {
            assert_eq!(about_z(&ellipse(0.0, less), [0.0, 1.0]), Some(Way::Round));
        }
        assert_eq!(about_z(&ellipse(0.0, 1e-4), [0.0, 1.0]), None);
        assert_eq!(about_z(&ellipse(0.01, 0.0), [0.0, 1.0]), None);
    }

    /// Faces beside each other along an edge that isn't told: clear only where no direction on either could run over.
    #[test]
    fn an_edge_not_told_is_clear_only_whichever_way_it_runs() {
        let mm = Length::from_mm;
        let (at, way) = (Frame::WORLD, Sense::Forward);
        let plane = Surface::Plane(Plane::new(at));
        let drum = Surface::Cylinder(Cylinder::new(at, mm(5.0), way).unwrap());
        let cone = Surface::Cone(Cone::new(at, mm(5.0), 0.3, way).unwrap());
        let ring = Surface::Torus(Torus::new(at, mm(12.0), mm(2.0), way).unwrap());
        let (out, hollow) = (-1.0, 1.0);
        let clear = |o: (&Surface, f64), w: (&Surface, f64), t: f64| {
            let [o, w] = [o, w].map(|(s, sign)| anywhere(s, sign).unwrap());
            stays_clear(o, w, t)
        };
        for t in [0.1, 1.0, 4.0, 6.0] {
            // bending away beside a plane or a hollow wall
            assert!(clear((&drum, out), (&plane, out), t));
            assert!(clear((&cone, out), (&drum, hollow), t));
            assert!(clear((&plane, out), (&cone, hollow), t));
            // up beside a plane, hollow rounds beside a cone, and a ring, which bends up on its inside
            assert!(!clear((&drum, hollow), (&plane, out), t));
            assert!(!clear((&ring, hollow), (&cone, out), t));
            assert!(!clear((&ring, out), (&plane, out), t));
            // both away: how much depends on the edge
            assert!(!clear((&drum, out), (&drum, out), t));
        }
    }

    /// A general net across a cone, neither its line nor a circle round it, isn't told.
    #[test]
    fn a_net_that_winds_up_a_cone_isn_t_told() {
        let p = [
            [10.0, 0.0, 0.0],
            [10.1, 1.5, 0.5],
            [9.9, 3.0, 1.0],
            [9.0, 4.5, 1.5],
        ];
        assert_eq!(about_z(&net(&p, 1.0), [0.0, 1.0]), None);
    }

    /// `n / 2` tetrahedra on one edge, the unit along z: a solid edge of `n` faces. The first one's edge from the origin along x
    /// is in `cut` equal pieces, so each of its two faces there has `cut + 2` uses; on the second the edge of all is the last of them.
    fn fan(n: u32, cut: u32) -> (Brep, EdgeId) {
        let doc = Document::default();
        let mut d = Draft::new();
        let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let region = d.add_region(true).unwrap();
        let inside = d.add_shell(ShellRecord::new(region)).unwrap();
        let mut points = vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 0.0, 1.0)];
        points.extend((0..n).map(|k| {
            let a = 2.0 * PI * f64::from(k) / f64::from(n);
            Point3::new(cos(a), sin(a), 0.0)
        }));
        let ids: Vec<_> = (points.iter())
            .map(|&p| d.add_vertex(VertexRecord::new(p)).unwrap())
            .collect();
        // the places along the edge in pieces, from the origin to the first corner
        let mut along = vec![(points[0], ids[0])];
        along.extend((1..cut).map(|k| {
            let p = Point3::new(f64::from(k) / f64::from(cut), 0.0, 0.0);
            (p, d.add_vertex(VertexRecord::new(p)).unwrap())
        }));
        along.push((points[2], ids[2]));
        let mut edges = std::collections::BTreeMap::new();
        for a in (2..points.len()).step_by(2) {
            let b = a + 1;
            for face in [[0, b, a], [0, a, 1], [0, 1, b], [a, b, 1]] {
                let mut uses = Vec::new();
                for (i, j) in [(0, 1), (1, 2), (2, 0)] {
                    let (p, q) = (face[i].min(face[j]), face[i].max(face[j]));
                    let pieces: &Vec<EdgeId> = edges.entry((p, q)).or_insert_with(|| {
                        let whole = [(points[p], ids[p]), (points[q], ids[q])];
                        let row = if (p, q) == (0, 2) { &along[..] } else { &whole };
                        let piece = |w: &[(Point3, _)]| {
                            let line = Line::new(w[0].0, w[1].0 - w[0].0).unwrap();
                            let shape = EdgeShape::Curve {
                                curve: Curve::Line(line),
                                interval: Extent1d::new(0.0, 1.0).unwrap(),
                            };
                            d.add_edge(EdgeGeom::new(shape, [w[0].1, w[1].1])).unwrap()
                        };
                        row.windows(2).map(piece).collect()
                    });
                    if face[i] < face[j] {
                        uses.extend(pieces.iter().map(|&e| (e, Sense::Forward)));
                    } else {
                        uses.extend(pieces.iter().rev().map(|&e| (e, Sense::Reversed)));
                    }
                }
                let [p, q, r] = face.map(|k| points[k]);
                let frame = Frame::new(p, (q - p).cross(r - p), q - p).unwrap();
                let plane = Surface::Plane(Plane::new(frame));
                let loops = d.exact_loops(&plane, &[uses], &doc).unwrap();
                d.add_face(FaceRecord::new(plane, [outside, inside], loops))
                    .unwrap();
            }
        }
        let axis = edges[&(0, 1)][0];
        d.order_fins(axis, ZONE).unwrap();
        (d.finish(&doc).map_err(|u| u.cause).unwrap().0, axis)
    }

    /// The faces on the edge `e` in radial order.
    fn round(b: &Brep, e: EdgeId) -> Vec<FaceId> {
        b.edge(e).unwrap().fins().map(|f| f.face).collect()
    }

    /// What the search of `body` with its faces `opened` takes, and how many edges it finds.
    fn searched(body: &Brep, opened: &BTreeSet<FaceId>) -> (u64, usize) {
        let mut budget = Budget::unlimited();
        let found = smooth_edges(body, opened, &mut budget, &Stop::new()).unwrap();
        (budget.used(), found.len())
    }

    /// A crowded edge's closed side is read once for all the open faces there: with all of them open, one, or half, the work grows
    /// as the number of faces, but for the unit for each open one with each closed one. With all open none is looked up.
    #[test]
    fn a_crowded_edge_is_read_once_for_all_its_open_faces() {
        let sizes = [32_u32, 128, 512].map(|n| {
            let (body, axis) = fan(n, 1);
            let on = round(&body, axis);
            let (all, half) = (on.len(), on.len() / 2);
            [all, half, 1].map(|k| {
                let opened = on.iter().take(k).copied().collect();
                let pairs = u64::try_from(k * (all - k)).unwrap();
                searched(&body, &opened).0 - pairs
            })
        });
        for k in 0..3 {
            let [a, b, c] = sizes.map(|row| row[k]);
            assert_eq!(c - b, 4 * (b - a), "{k}: {a} {b} {c}");
        }
        // an open face's three uses, and two fins and a proof for each of its other edges: no use of the axis is looked up
        let [all, ..] = sizes[2];
        assert!(all <= 512 * 16, "{all}");
    }

    /// The use asked for is the last of a face of many: the face is read whole, once, and that is paid for, the same whether the
    /// body has made an index of its own before or not.
    #[test]
    fn a_late_use_on_a_long_face_is_paid_for_cold_and_warm() {
        let sizes = [512_u32, 4096, 16384].map(|cut| {
            let (body, axis) = fan(4, cut);
            let long = body.edge(axis).unwrap();
            let on = round(&body, axis);
            let uses = |f: &FaceId| body.face(*f).unwrap().uses().count();
            let short = *on.iter().find(|f| uses(f) == 3).unwrap();
            let opened = [short].into();
            let cold = searched(&body, &opened);
            // the body's own index is made here
            let late = long.uses().map(scx_brep::Use::position).max();
            assert_eq!(late, usize::try_from(cut + 1).ok());
            assert_eq!(searched(&body, &opened), cold, "{cut}");
            cold.0
        });
        let [a, b, c] = sizes;
        // a unit for each use of the long face whose last use is asked for; the other one's is found near its start
        assert_eq!([b - a, c - b], [4096 - 512, 16384 - 4096], "{sizes:?}");
    }

    /// A short grant is a spent budget, one unit short too, and a stop is heard at whatever payment it comes, in the long face too.
    #[test]
    fn a_long_face_is_read_on_the_budget_and_stops_in_it() {
        let (body, axis) = fan(4, 512);
        let on = round(&body, axis);
        let uses = |f: &FaceId| body.face(*f).unwrap().uses().count();
        let opened = [*on.iter().find(|f| uses(f) == 3).unwrap()].into();
        let whole = searched(&body, &opened).0;
        let run = |grant: u64, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let done = smooth_edges(&body, &opened, &mut budget, stop).map(|found| found.len());
            (done, budget.used())
        };
        assert!(run(whole, &Stop::new()).0.is_ok());
        for grant in [0, 1, 64, whole / 2, whole - 1] {
            let done = run(grant, &Stop::new()).0;
            assert!(matches!(done, Err(OffsetError::Exhausted)), "{grant}");
        }
        for left in [0, 1, 60, 130, 300, 500] {
            let (done, used) = stopped_after(left, |stop| run(u64::MAX, stop));
            assert!(matches!(done, Err(OffsetError::Stopped)), "{left}");
            // no payment but a tangency's or a reading's is of more than a unit
            assert!((left..left + 64).contains(&used), "{left}: {used}");
        }
    }

    /// A sheet on the seam of a drum, half a degree off its tangent plane: the drum meets that edge twice, and each of its
    /// two uses is beside the sheet, with its own image.
    #[test]
    fn a_face_that_meets_the_edge_twice_is_there_with_both_uses() {
        let doc = Document::default();
        let drum = {
            let mut plain = PlainCx::new();
            let p = Point2::new;
            let corners = [
                p(0.0, 0.0),
                p(5.0, 0.0),
                p(5.0, 10.0),
                p(0.0, 10.0),
                p(0.0, 0.0),
            ];
            let sides = corners.windows(2).map(|w| Segment::line(w[0], w[1]));
            let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
            let origin = Point3::new(0.0, 0.0, 0.0);
            let axis = Frame::new(origin, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
            let turn = scx_make::Turn::Full;
            scx_make::revolve(&region, &axis, turn, &mut plain.cx(&doc))
                .unwrap()
                .body
        };
        let twice = |e: &scx_brep::Edge<'_>| {
            let mut on = e.fins().map(|f| f.face);
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            ) && on.next() == on.next()
                && matches!(
                    e.uses().next().unwrap().face().surface(),
                    Surface::Cylinder(_)
                )
        };
        let seam = drum.edges().find(twice).unwrap();
        let ends = seam.ends().map(|v| drum.vertex(v).unwrap().point());
        let up = ends[1] - ends[0];
        let axis = Vec3::Z;
        let from = (ends[0] - Point3::new(0.0, 0.0, ends[0].z)) / 5.0;
        let turn = 0.5_f64.to_radians();
        let out = axis.cross(from) * cos(turn) + from * sin(turn);
        let mut d = drum.edit();
        // the sheet stands in the open beside the drum: on the drum's outer shell
        let sides = seam.uses().next().unwrap().face().record().sides;
        let open = |s: &ShellId| drum.shell(*s).unwrap().region().id() == RegionId::OUTSIDE;
        let shell = sides.into_iter().find(open).unwrap();
        let far = ends.map(|p| p + out * 3.0);
        let to = far.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
        let mut line = |[a, b]: [Point3; 2], ends| {
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(a, b - a).unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
        };
        let at = seam.ends();
        let uses = vec![
            (seam.id(), Sense::Forward),
            (line([ends[1], far[1]], [at[1], to[1]]), Sense::Forward),
            (line([far[1], far[0]], [to[1], to[0]]), Sense::Forward),
            (line([far[0], ends[0]], [to[0], at[0]]), Sense::Forward),
        ];
        let frame = Frame::new(ends[0], up.cross(out), up).unwrap();
        let plane = Surface::Plane(Plane::new(frame));
        let loops = d.exact_loops(&plane, &[uses], &doc).unwrap();
        let sheet = d
            .add_face(FaceRecord::new(plane, [shell, shell], loops))
            .unwrap();
        d.order_fins(seam.id(), ZONE).unwrap();
        let body = d.finish_checking_all(&doc).map_err(|u| u.cause).unwrap().0;
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let found = smooth_edges(&body, &[sheet].into(), &mut budget, &stop).unwrap();
        let [a, b] = &found[..] else {
            panic!("{}", found.len());
        };
        assert!(
            [a, b]
                .iter()
                .all(|x| x.uses[0].face().id() == sheet && !x.smooth)
        );
        let [a, b] = [a, b].map(|x| x.uses[1]);
        assert_eq!(a.face().id(), b.face().id());
        assert!(a.sense() != b.sense() && a.position() != b.position());
        // one line of the drum, a whole turn apart on its chart
        assert!((a.uv_at(0.5).x - b.uv_at(0.5).x).abs() > 1.0);
    }

    /// A post of radius 10 with a hollow foot of 2, `2 h` of a turn about z, its edges round the axis as `stored`. Returned with the
    /// foot and the post's side.
    fn sector(h: f64, stored: Stored) -> (Brep, [FaceId; 2]) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let p = Point2::new;
        let corners = [p(10.0, 7.0), p(10.0, 15.0), p(4.0, 15.0), p(4.0, 0.0)];
        let more = [p(20.0, 0.0), p(20.0, 5.0), p(12.0, 5.0)];
        let all = [&corners[..], &more[..]].concat();
        let mut sides: Vec<_> = all.windows(2).map(|w| Segment::line(w[0], w[1])).collect();
        sides.push(Segment::arc(p(12.0, 7.0), all[6], all[0], Sense::Reversed));
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let origin = Point3::new(0.0, 0.0, 0.0);
        let axis = Frame::new(origin, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
        let turn = scx_make::Turn::Partial { from: -h, to: h };
        let mut body = scx_make::revolve(&region, &axis, turn, cx).unwrap().body;
        if stored != Stored::Circle {
            let mut d = body.edit();
            for e in body.edges() {
                if let EdgeShape::Curve { curve, interval } = e.shape()
                    && let Curve::Circle(c) = curve
                    && c.frame().z().as_vec().z.abs() > 0.5
                {
                    d.edge_mut(e.id()).unwrap().shape = if let Stored::Ellipse(less) = stored {
                        let short = Length::from_mm(c.radius().mm() - less);
                        let round = Ellipse::new(*c.frame(), c.radius(), short, c.sense());
                        EdgeShape::Curve {
                            interval: *interval,
                            curve: Curve::Ellipse(round.unwrap()),
                        }
                    } else {
                        let net = curve.nurbs_over(*interval).unwrap();
                        EdgeShape::Curve {
                            interval: net.domain(),
                            curve: Curve::Nurbs(Arc::new(net)),
                        }
                    };
                }
            }
            for f in body.faces() {
                let (proofs, mut budget) = (scx_brep::op::Proofs::Prove, Budget::unlimited());
                d.write_pcurves_fitting(f.id(), &doc, proofs, &mut budget, &Stop::new())
                    .unwrap();
            }
            body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        }
        let of = |want: &dyn Fn(&Surface) -> bool| {
            body.faces().find(|f| want(f.surface())).unwrap().id()
        };
        let foot = of(&|s| matches!(s, Surface::Torus(_)));
        let post =
            of(&|s| matches!(s, Surface::Cylinder(c) if (c.radius().mm() - 10.0).abs() < 1e-9));
        (body, [foot, post])
    }

    /// The foot open: the post's wall would run on over it, whatever the sector's width and however its edges are kept. With a short
    /// arc taken for a line nothing was told, and the offset went on. The post open: its wall ends clear.
    #[test]
    fn a_short_foot_is_told_as_a_long_one() {
        for h in [0.0005, 0.0015, 0.2] {
            for stored in [
                Stored::Circle,
                Stored::Net,
                Stored::Ellipse(0.0),
                Stored::Ellipse(1e-8),
            ] {
                let (body, [foot, post]) = sector(h, stored);
                let ask = |open: FaceId, t: f64| {
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let open = [open].into();
                    slanted(&body, Length::from_mm(t), &open, &mut budget, &stop).unwrap()
                };
                for t in [0.35, 2.0] {
                    let found = ask(foot, t).unwrap_or_else(|| panic!("{h} {stored:?} {t}"));
                    assert_eq!(found[0], foot);
                    assert_eq!(ask(post, t), None);
                }
            }
        }
    }

    /// Against cosines worked by hand: a quarter from the top, one over the top, one over the bottom, a whole turn.
    #[test]
    fn the_cosines_of_an_arc_are_its_least_and_most() {
        for (mid, half, want) in [
            (0.25 * PI, 0.25 * PI, [0.0, 1.0]),
            (-0.25 * PI, 0.25 * PI, [0.0, 1.0]),
            (PI / 6.0, PI / 3.0, [0.0, 1.0]),
            (PI, PI / 3.0, [-1.0, -0.5]),
            (
                1.75 * PI,
                0.1 * PI,
                [0.453_990_499_739_547, 0.891_006_524_188_368],
            ),
            (0.3, PI, [-1.0, 1.0]),
        ] {
            let got = cosines(mid, half);
            let off = (got[0] - want[0]).abs().max((got[1] - want[1]).abs());
            assert!(off < 1e-12, "{mid} {half}: {got:?}");
        }
    }
    /// A row of 1,000 edges side by side: all paid for; a short grant ends in it as a spent budget and a stop within a block.
    /// An edge that isn't smooth with its middle at the same place takes the answer back.
    #[test]
    fn a_long_row_of_edges_is_read_on_the_budget_and_stops_in_it() {
        let mut row: Vec<_> = (0..1000)
            .map(|k| (Point3::new(0.0, f64::from(k), 0.0), true))
            .collect();
        let at = row[700].0;
        let go = Stop::new();
        let run = |row: &[(Point3, bool)], grant: u64| {
            let mut budget = Budget::new(grant);
            let found = all_smooth_at(at, row.iter(), 5e-6, &mut budget, &go);
            (found, budget.used())
        };
        let (found, whole) = run(&row, u64::MAX);
        assert_eq!((found.unwrap(), whole), (true, 1000));
        for grant in [0, 63, 64, 500, 999] {
            assert!(
                matches!(run(&row, grant).0, Err(OffsetError::Exhausted)),
                "{grant}"
            );
        }
        for set in [1, 130, 900] {
            let (stop, mut read) = (Stop::new(), 0);
            let some = row.iter().inspect(|_| {
                read += 1;
                if read == set {
                    stop.set();
                }
            });
            let found = all_smooth_at(at, some, 5e-6, &mut Budget::unlimited(), &stop);
            assert!(matches!(found, Err(OffsetError::Stopped)), "{set}");
            assert!((set..set + 64).contains(&read), "{set}: {read}");
        }
        row.push((at, false));
        assert!(!run(&row, u64::MAX).0.unwrap());
        assert!(!run(&row[..700], u64::MAX).0.unwrap());
    }
}
