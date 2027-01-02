// Written for solidcorex. Apache-2.0.
//! A union that joins elsewhere the two sides of an operand's own line of four fins, asked
//! again a part at a time (PF3407; Brett's Q4-A, the 12-12 connectivity ruling).
//!
//! A union keeps a crevice's line (a cylinder touching a parallel cylinder, or lying along a
//! plane, within the zone) as the edge of four fins of two solids (D5) only where the line is
//! the sole link between the two sides ([`crate::mouth::sole_links`]); everywhere else the
//! crevice is closed. That rule reads the two operands' faces as they meet, so a line already
//! inside one operand (two pins united first, then a block they both stand on) is no pair of
//! the union and would be kept though the union now joins its sides: the result would hang
//! on the order the solids came in.
//!
//! Here such an operand is taken apart at its lines into the solids either side of them (its
//! solid regions: only lines and points join two solid regions of one body), and the union
//! is asked a part at a time, the other operand first: each line is then a pair of two
//! operands again, read by the same rule on what the union has joined so far. A line whose
//! sides the other operand joins is closed, one it does not join stays the edge of four fins,
//! as either order of the solids gives.
//!
//! - **When.** Only an operand with such a line between two solid regions, both of whose
//!   boxes the other operand's box meets: an operand that meets one side at most cannot join
//!   them, and the union is asked once as before. The steps are plain unions: a part is not
//!   taken apart again.
//! - **Order.** The operand with the lines' first part (its least region, with every solid not
//!   beside such a line), then the other operand (its own parts in turn where it has lines),
//!   then the rest of the parts by region. Of three or more solids joined only by lines, a
//!   line whose sides only a later part joins is read before that part comes: it stays (open,
//!   PF3407 as built in 88).
//! - **Parts.** Each part is the operand's faces on its regions, the faces either side of a
//!   line on one surface (a middle pin's wall, split along both its lines) merged again, so
//!   each line lies inside a face or on its seam, as on a solid of its own (a cylinder's
//!   wall, and a plane's faces beside a plane-cylinder line, PF3528). The operand's
//!   records of what it left out go with the first part only, so the result lists them once;
//!   the record of a neck collapsed into such a line ([`Brep::removed_on`]) goes where the
//!   steps' result is proved to hold what the neck filled ([`settle_necks`]).
//!   An operand's own line inside a step's operand joins nothing either
//!   ([`crate::mouth::sole_links`]): a solid that only lines join to the rest stays apart in
//!   every order.
//! - **Lineage.** Each step's changes are composed in turn ([`Changes::then`]); a part of
//!   operand 0 taken as a step's operand 1 is read as operand 0's own (its ids are operand
//!   0's), so the changes are against operand 0, operand 1's entities named as operand 1, as
//!   one union's.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, MergeFaces, Removed, Report};
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Entity, EntityChanges, FaceId, FaceSide, LinePiece, Operand,
    Origin, Origins, RegionId, Tracked,
};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::boolean::{BooleanOp, NoItems, combine_with};
use crate::cells::Rule;
use crate::error::{BooleanDefect, BooleanError};
use crate::filled::Lens;

/// The solid region a face bounds; `None` for a face with solid on both sides or neither.
pub(crate) fn solid_of(body: &Brep, f: FaceId) -> Option<RegionId> {
    let face = body.face(f)?;
    let mut solid = [FaceSide::Front, FaceSide::Back]
        .into_iter()
        .map(|s| face.shell(s).region())
        .filter(|r| r.is_solid())
        .map(scx_brep::Region::id);
    let one = solid.next()?;
    solid.next().is_none().then_some(one)
}

/// The solid regions of `body` beside a crevice's line between two of them, and the lines:
/// edges of four fins on the faces of a mouthed pair (a plane and a cylinder, or two
/// cylinders), whose fins bound two solid regions. Its work is one pass over the edges.
fn lined(body: &Brep) -> (BTreeSet<RegionId>, BTreeSet<EdgeId>) {
    let mut out = BTreeSet::new();
    let mut lines = BTreeSet::new();
    for e in body.edges().filter(|e| e.fins().len() == 4) {
        let faces: BTreeSet<FaceId> = e.fins().map(|f| f.face).collect();
        let regions: BTreeSet<RegionId> = faces.iter().filter_map(|&f| solid_of(body, f)).collect();
        if regions.len() != 2 {
            continue;
        }
        let surfaces: Vec<&Surface> = faces
            .iter()
            .filter_map(|&f| body.face(f).map(scx_brep::Face::surface))
            .collect();
        let mouthed = surfaces.iter().enumerate().any(|(i, s)| {
            surfaces
                .iter()
                .skip(i + 1)
                .any(|t| crate::mouth::crevice_pair(s, t))
        });
        if mouthed {
            out.extend(regions);
            lines.insert(e.id());
        }
    }
    (out, lines)
}

/// The box of each solid region of `body`, over its faces.
fn region_boxes(body: &Brep) -> BTreeMap<RegionId, Extent3d> {
    let mut out: BTreeMap<RegionId, Extent3d> = BTreeMap::new();
    for face in body.faces() {
        let (Some(r), Some(bx)) = (solid_of(body, face.id()), face.bounding_box()) else {
            continue;
        };
        let merged = out.get(&r).map_or(bx, |o| o.union(bx));
        out.insert(r, merged);
    }
    out
}

/// The parts `body` is taken apart into against `other` (module docs): `None` where it has no
/// line between two solid regions that `other`'s box both meets. Else the regions to take
/// out one at a time, in order (the least such region stays with the rest).
fn parts_of(body: &Brep, other: &Brep) -> Option<Vec<RegionId>> {
    let (lined, _) = lined(body);
    if lined.len() < 2 {
        return None;
    }
    let reach = other.bounding_box()?;
    let boxes = region_boxes(body);
    let met: Vec<RegionId> = lined
        .iter()
        .copied()
        .filter(|r| boxes.get(r).is_some_and(|b| !b.are_disjoint(&reach, 0.0)))
        .collect();
    (met.len() >= 2).then(|| lined.into_iter().skip(1).collect())
}

/// A part of a body taken apart ([`split`]): its body, its changes from the whole, and the
/// whole's faces and edges each of its own stands for where the part merged them.
struct Part {
    body: Brep,
    changes: Changes,
    took: Took,
}

/// A neck an operand collapsed into its own line ([`Brep::removed_on`]), where the line is
/// taken apart: its record, the operand's `index`th, and the contact it answers for. `from` is
/// that operand, whose walls tell where the neck ended.
struct Neck<'a> {
    from: &'a Brep,
    index: usize,
    record: Removed,
    piece: LinePiece,
}

/// The necks `body` collapsed into the lines it is taken apart at: those whose record names
/// such a line. A record that names none (which contact it answers for is not known) is not
/// here: it is carried as it is.
fn necks(body: &Brep) -> Vec<Neck<'_>> {
    if (0..body.removed().len()).all(|i| body.removed_on(i).is_none()) {
        return Vec::new();
    }
    let (_, lines) = lined(body);
    let mut out = Vec::new();
    for (index, &record) in body.removed().iter().enumerate() {
        let Some(piece) = body.removed_on(index) else {
            continue;
        };
        if body.removed_along(index).any(|e| lines.contains(&e)) {
            out.push(Neck {
                from: body,
                index,
                record,
                piece,
            });
        }
    }
    out
}

/// A contact a record keeps, and the result's edges along it.
type At = (LinePiece, Vec<EdgeId>);

/// What of a neck's record a step's result still answers for.
enum Left {
    /// Nothing: the result's solid holds the whole neck.
    Nothing,
    /// What may be missing at the neck's ends alone: a part of the record's own figures.
    Ends(Removed),
    /// The whole record.
    Whole,
}

/// What of `n`'s record `body`, the last step's result, answers for ([`settle_necks`]).
fn left_of(
    n: &Neck<'_>,
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Left, BooleanError> {
    let (r, up) = (n.record, 1.0 + gamma(8));
    let zone = body.resolution().zone().mm();
    // An estimate gives no width to look within ([`Removed::owed`]).
    if r.owed.is_some() {
        return Ok(Left::Whole);
    }
    let lens = Lens::of(&r, &n.piece, zone);
    let Some(open) = lens.open(body, budget, stop)? else {
        return Ok(Left::Whole);
    };
    if !lens.stops(n.from, budget, stop)? {
        return Ok(Left::Whole);
    }
    if open <= 0.0 {
        return Ok(Left::Nothing);
    }
    // The area bounds the neck's side on a wall over its whole run, no shorter than the piece.
    let area = r.area / n.piece.length() * open * up;
    let bound = r.bound * (area / r.area) * up;
    Ok(if area < r.area && bound < r.bound {
        Left::Ends(Removed {
            how: r.how,
            area,
            bound,
            owed: r.owed,
        })
    } else {
        Left::Whole
    })
}

/// The two walls that meet along the contact of `body`'s `i`th removed feature: the surfaces of
/// the faces at its edges, where they are two.
fn walls(body: &Brep, i: usize) -> Option<[&Surface; 2]> {
    let mut out: Vec<&Surface> = Vec::new();
    for e in body.removed_along(i) {
        for fin in body.edge(e)?.fins() {
            let s = body.face(fin.face)?.surface();
            if !out.contains(&s) {
                out.push(s);
            }
        }
    }
    <[&Surface; 2]>::try_from(out).ok()
}

/// Whether `body`'s `i`th removed feature is `n`'s neck, or a part of it, read again: between
/// the same two walls, at a contact each end of which lies on `n`'s piece but for rounding:
/// neither past its ends nor beside its line (both are straight, so all between lies on it).
///
/// Proof that `n`'s record then bounds it: the lens between two walls is one region about their
/// contact, and `n`'s figures are of the whole of it, read over the walls' full height; a union
/// only takes from the walls, unless the contact grows with them.
fn same_contact(n: &Neck<'_>, body: &Brep, i: usize) -> bool {
    let Some(piece) = body.removed_on(i) else {
        return false;
    };
    let (Some([a, b]), Some([p, q])) = (walls(n.from, n.index), walls(body, i)) else {
        return false;
    };
    if !((a == p && b == q) || (a == q && b == p)) {
        return false;
    }
    let ([from, _], dir, length) = (n.piece.ends(), n.piece.dir(), n.piece.length());
    piece.ends().into_iter().all(|x| {
        let (v, o) = (x - from, Point3::new(0.0, 0.0, 0.0));
        let off = gamma(64) * ((x - o).length() + (from - o).length() + length);
        let s = v.dot(dir);
        -off <= s && s <= length + off && (v - dir * s).length() <= off
    })
}

/// `body`, the last step's result, answering for the necks `held` its operands collapsed into
/// lines the steps read again (PF6251). A neck's record goes only where the result's solid is
/// proved to hold all the neck filled ([`crate::filled`]: the steps joined the line's sides).
/// Where it holds all but the neck's ends (a filler flush with them), a record of the ends
/// alone takes its place, its figures their part of the neck's, with no contact. Else the
/// record stays whole with its bound, on the edges still along the contact between the neck's own
/// two walls, or with no place where none is or the walls are not known: another edge of four
/// fins on that line, between other walls, is not its contact.
///
/// A step may read the operand's own contact again and record it as new. Where a record stays
/// whole, such a one goes ([`same_contact`]), so the neck is listed once, by the bound of all
/// of it. The place alone does not make two records one: two may lie on one piece of a line from
/// different walls (a pair of rods and the same pair a hair off), and both stay. So do two not
/// proved the same: the sum is a bound all the same.
///
/// The work is charged to `budget`, what the steps left of the operation's.
///
/// perf: nothing without such a neck; else, for each, a pass over the result's faces, two over
/// its operand's where the first proves it filled, one over the result's edges where the record
/// stays whole, and the result finished again where anything stays.
fn settle_necks(
    body: Brep,
    held: &[Neck<'_>],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Brep, BooleanError> {
    let reach = body.resolution().zone().mm();
    let mut stay: Vec<(Removed, Option<At>)> = Vec::new();
    let mut again: BTreeSet<usize> = BTreeSet::new();
    for n in held {
        match left_of(n, &body, budget, cx.stop)? {
            Left::Nothing => {}
            Left::Ends(r) => stay.push((r, None)),
            Left::Whole => {
                let own = walls(n.from, n.index);
                let between = |e: &scx_brep::Edge<'_>| {
                    own.is_some_and(|walls| {
                        walls.iter().all(|&w| {
                            let mut at = e.fins().filter_map(|f| body.face(f.face));
                            at.any(|f| f.surface() == w)
                        })
                    })
                };
                let on = |e: &scx_brep::Edge<'_>| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        e.fins().len() >= 4
                            && n.piece.shared(curve, *interval, reach).is_some()
                            && between(e)
                    }
                    EdgeShape::Collapsed => false,
                };
                budget.charge(body.edges().len() as u64)?;
                budget.charge(body.removed().len() as u64)?;
                again.extend((0..body.removed().len()).filter(|&i| same_contact(n, &body, i)));
                let there = body.edges().filter(on).map(scx_brep::Edge::id).collect();
                stay.push((n.record, Some((n.piece, there))));
            }
        }
    }
    if stay.is_empty() {
        return Ok(body);
    }
    let mut draft = body.edit();
    draft.retain_removed(|i| !again.contains(&i));
    for (r, at) in stay {
        match at {
            Some((piece, there)) => draft.note_removed_along(r, piece, there),
            None => draft.note_removed(r),
        }
    }
    draft
        .finish_sides_carried(cx.doc, &[&body])
        .map(|(b, _)| b)
        .map_err(|_| BooleanError::Defect(BooleanDefect::Build))
}

/// The whole's entities each survivor of a part's merges (a face or an edge) took in.
pub(crate) type Took = BTreeMap<Entity, Vec<Entity>>;

/// The merges of one kind of `c`: each survivor with what it took in.
fn took<I: Tracked + Into<Entity>>(
    c: &EntityChanges<I>,
) -> impl Iterator<Item = (Entity, Vec<Entity>)> + '_ {
    c.merged.iter().map(|m| {
        (
            m.survivor.into(),
            m.absorbed.iter().map(|&x| x.into()).collect(),
        )
    })
}

/// `body` taken apart: the rest (every face not on the regions of `out`), then each region of
/// `out` alone, each with its changes from `body`. In each part the faces either side of a
/// line on one surface (a pin's wall, split along the lines it touched its neighbours by)
/// merge again, as one face: a line is a pair of the union's two operands again only where
/// it lies inside a face or on its seam (crevice-review-2 FIX 2: three pins in a row); a
/// plane's faces either side of a plane-cylinder line stay apart (crevice-review-3 FIX 1). The
/// features `body` left out are carried by the rest alone (FIX 3: once in the result), less
/// `held`, the necks collapsed into those lines, which the steps read again.
fn split(
    body: &Brep,
    out: &[RegionId],
    held: &[Neck<'_>],
    cx: &Cx<'_>,
) -> Result<Vec<Part>, BooleanError> {
    let defect = || BooleanError::Defect(BooleanDefect::Build);
    let taken: BTreeSet<RegionId> = out.iter().copied().collect();
    let (_, lines) = lined(body);
    let mut by: BTreeMap<Option<RegionId>, BTreeSet<FaceId>> = BTreeMap::new();
    for face in body.faces() {
        let r = solid_of(body, face.id()).filter(|r| taken.contains(r));
        by.entry(r).or_default().insert(face.id());
    }
    let mut parts = Vec::with_capacity(out.len() + 1);
    for (i, key) in core::iter::once(None)
        .chain(out.iter().copied().map(Some))
        .enumerate()
    {
        let faces = by.get(&key).ok_or_else(defect)?;
        let mut draft = crate::stop::without_draft(body, faces);
        draft.retain_removed(|r| i == 0 && held.iter().all(|h| h.index != r));
        // A face split along a line, a cylinder's wall or a plane beside a plane-cylinder
        // line, is merged again (PF3528). crevice-review-3 FIX 1 kept the plane's two faces
        // while the next step's build refused the merged plane (`Defect(Build)`, the mouth
        // end's piece of a boundary edge recording no stand-off); that record is PF3538.
        let walls: BTreeSet<EdgeId> = draft
            .edges()
            .filter(|e| lines.contains(&e.id()))
            .map(scx_brep::Edge::id)
            .collect();
        // perf: one merge walk per part holding a line's two wall faces (88, PF3407 FIX 2).
        if !walls.is_empty() {
            let protected: BTreeSet<EdgeId> = draft
                .edges()
                .map(scx_brep::Edge::id)
                .filter(|e| !walls.contains(e))
                .collect();
            draft
                .merge_faces(&protected, cx.doc)
                .map_err(|_| defect())?;
        }
        let (part, changes) = draft.finish(cx.doc).map_err(|_| defect())?;
        let took: Took = took(&changes.faces).chain(took(&changes.edges)).collect();
        parts.push(Part {
            body: part,
            changes,
            took,
        });
    }
    Ok(parts)
}

/// `c` with operand `k`'s entities marked as the edited body's own where `as_own` (a part of
/// the edited body taken as a step's operand: [`AS_OWN`], read as its own once every step is
/// composed, [`settled`]), else kept as operand `k`'s (a part of the other operand). A
/// coincidence of an own entity onto itself (the line's edge and its ends, which both parts
/// hold under one id) is no change.
///
/// A survivor of the part's own merges ([`Took`]) stands for what it took in too, so every
/// face a part's merge absorbed is named in the result, for either operand
/// (crevice-review-3 FIX 3).
pub(crate) fn own(mut c: Changes, k: Operand, took: &Took, as_own: bool) -> Changes {
    fn kind<I: Tracked>(
        e: &mut EntityChanges<I>,
        k: Operand,
        as_own: bool,
        read: &impl Fn(Origin) -> Vec<Origin>,
    ) {
        for (_, origins) in &mut e.created {
            *origins = Origins::new(origins.iter().flat_map(|&o| read(o)).collect());
        }
        // A survivor of the step's own merge that took in a new entity made from the part
        // names that entity in `taken` (PF3531: the block's face that took in a piece of a
        // pin part's wall).
        for m in &mut e.merged {
            m.taken = m.taken.iter().flat_map(|&o| read(o)).collect();
            m.taken.sort_unstable();
            m.taken.dedup();
        }
        if as_own {
            e.coincident.retain(|c| c.operand != k);
        }
    }
    let to = if as_own { AS_OWN } else { k };
    let read = |o: Origin| -> Vec<Origin> {
        match o {
            Origin::Operand(j, x) if j == k => core::iter::once(x)
                .chain(took.get(&x).into_iter().flatten().copied())
                .map(|y| Origin::Operand(to, y))
                .collect(),
            o => vec![o],
        }
    };
    kind(&mut c.faces, k, as_own, &read);
    kind(&mut c.edges, k, as_own, &read);
    kind(&mut c.vertices, k, as_own, &read);
    c
}

/// The operand number a part of the edited body carries as a step's tool until every step
/// is composed: its ids are the edited body's own, not those of the step's body, so they
/// may not be resolved against an earlier step's result (PF3531: one face came out as the
/// block's `FaceId(17)`, a face the block does not have). Never in a result ([`settled`]).
const AS_OWN: Operand = Operand::from_raw(u32::MAX);

/// `c`, composed over every step, with [`AS_OWN`]'s entities read as the edited body's own,
/// and its splits found again from those origins ([`Changes::then`] with no next edit).
pub(crate) fn settled(mut c: Changes, body: &Brep) -> Changes {
    fn read(o: Origin) -> Origin {
        match o {
            Origin::Operand(k, y) if k == AS_OWN => Origin::of(y).unwrap_or(Origin::Free),
            o => o,
        }
    }
    fn kind<I: Tracked>(e: &mut EntityChanges<I>) {
        for (_, origins) in &mut e.created {
            *origins = Origins::new(origins.iter().map(|&o| read(o)).collect());
        }
        for m in &mut e.merged {
            for o in &mut m.taken {
                *o = read(*o);
            }
            m.taken.sort_unstable();
            m.taken.dedup();
        }
        e.coincident.retain(|c| c.operand != AS_OWN);
    }
    kind(&mut c.faces);
    kind(&mut c.edges);
    kind(&mut c.vertices);
    c.then(Changes::default(), body, |k| k)
}

/// The union of `a` and `b` asked a part at a time (module docs), or `None` where neither
/// operand has a line the other could join.
///
/// # Errors
///
/// Any error of a step's union; [`BooleanError::Defect`] where a part does not finish.
pub(crate) fn rejoined(
    a: &Brep,
    b: &Brep,
    across: MergeFaces,
    cx: &mut Cx<'_>,
) -> Option<Result<Done<NoItems>, BooleanError>> {
    let (pa, pb) = (parts_of(a, b), parts_of(b, a));
    if pa.is_none() && pb.is_none() {
        return None;
    }
    Some(steps(a, b, pa.as_deref(), pb.as_deref(), across, cx))
}

/// [`rejoined`]'s steps, `a` and `b` taken apart where `pa` and `pb` say ([`parts_of`]).
fn steps(
    a: &Brep,
    b: &Brep,
    pa: Option<&[RegionId]>,
    pb: Option<&[RegionId]>,
    across: MergeFaces,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    let rule = Rule::of(BooleanOp::Union);
    let limit = cx.settings.budget;
    let one = Operand::from_raw(1);
    // What runs out of what is left ran out of the operation's budget.
    let whole_limit = |e| match e {
        BooleanError::Exhausted { .. } => BooleanError::Exhausted { limit },
        other => other,
    };
    // perf: one union per part where the other operand could join a line's sides (PF3407):
    // two pins united, then a block they stand on, 3.73M (four fins left) to 55.60M
    // instructions (pin 51.51M); a block on one pin only, 4.87M to 16.64M (pin 44.15M) (88,
    // PF3407 as built).
    let held_a = pa.map_or_else(Vec::new, |_| necks(a));
    let held_b = pb.map_or_else(Vec::new, |_| necks(b));
    let mut a_parts = match pa {
        Some(out) => split(a, out, &held_a, cx)?,
        None => Vec::new(),
    };
    let b_parts = match pb {
        Some(out) => split(b, out, &held_b, cx)?,
        None => Vec::new(),
    };
    let (mut body, mut changes) = if a_parts.is_empty() {
        (None, None)
    } else {
        let first = a_parts.remove(0);
        (Some(first.body), Some(first.changes))
    };
    let mut report = Report::empty(0);
    // Each step's tool, with the merges its part made and whether it is a part of `a`.
    let b_steps: Vec<(&Brep, Option<&Took>, bool)> = if b_parts.is_empty() {
        vec![(b, None, false)]
    } else {
        b_parts
            .iter()
            .map(|p| (&p.body, Some(&p.took), false))
            .collect()
    };
    let a_steps: Vec<(&Brep, Option<&Took>, bool)> = b_steps
        .into_iter()
        .chain(a_parts.iter().map(|p| (&p.body, Some(&p.took), true)))
        .collect();
    for (tool, took, of_a) in a_steps {
        let settings = cx.settings.with_budget(limit.saturating_sub(report.work));
        let done = {
            let left = body.as_ref().unwrap_or(a);
            let mut step = Cx::new(cx.doc, &settings, cx.scratch, cx.stop, cx.trace);
            combine_with(left, tool, &rule, across, &mut step)
        }
        .inspect_err(|_| cx.scratch.note_unreported(report.work))
        .map_err(whole_limit)?;
        let Done {
            body: made,
            changes: step,
            report: r,
        } = done;
        let step = match took {
            Some(took) => own(step, one, took, of_a),
            None => step,
        };
        changes = Some(match changes {
            None => step,
            Some(c) => c.then(step, &made, |k| k),
        });
        report.work = report.work.saturating_add(r.work);
        report.warnings.extend(r.warnings);
        report.raised.extend(r.raised);
        body = Some(made);
    }
    let (Some(body), Some(changes)) = (body, changes) else {
        return Err(BooleanError::Defect(BooleanDefect::Build));
    };
    let changes = settled(changes, &body);
    let held: Vec<Neck<'_>> = held_a.into_iter().chain(held_b).collect();
    let mut budget = Budget::new(limit.saturating_sub(report.work));
    let body = settle_necks(body, &held, &mut budget, cx)
        .inspect_err(|_| {
            cx.scratch
                .note_unreported(report.work.saturating_add(budget.used()));
        })
        .map_err(whole_limit)?;
    report.work = report.work.saturating_add(budget.used());
    // Two parts of one operand may meet at a vertex alone: that touch is the operand's own.
    Ok(Done::new(body, changes, report).say_pinched(&[a, b]))
}
