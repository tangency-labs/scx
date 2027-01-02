// Written for solidcorex. Apache-2.0.
//! The shell of a body in several pieces (row `PF11848`): each piece is hollowed by the rule one
//! piece has, with the picks that are its own, and the walls are put together.
//!
//! **Pieces.** A piece is a lump of the body with the voids inside it ([`Brep::part`]); one that
//! stands in another's hollow is a piece of its own. The hollow of a piece lies inside that piece,
//! so a wall inward reaches no other piece. A wall outward may reach one: what two walls both fill
//! is one wall, and no wall stands in a piece, which is a hollow now.
//!
//! **A piece with no room.** Every place in it is within the wall of a face that stays, so it stays
//! solid beside the others and is named for that ([`stays_solid`]). Read from the faces before anything is hollowed; a piece
//! that isn't proved to have no room is shelled, and refused as it would be alone. Where no piece
//! has room the answer is the first one's.
//!
//! **Covered picks.** A wall outward may close the opening of a piece beside it. That pick can't
//! open, as in one body (`crate::shell`), and the shell is made without it.
//!
//! **Lineage.** The first piece keeps its ids. What the others bring is new and comes from the
//! body's entity it is or is the offset of.
//!
//! perf: one shell and one union for each piece, and outward one difference for each piece
//! that a wall of another comes near.

use std::collections::BTreeMap;

use scx_boolean::{BooleanOp, NoItems, boolean, uncontacted};
use scx_brep::op::{Cx, Done, Event, NotHonoured, Report, Warning, WarningKind, carried};
use scx_brep::{
    Brep, Changes, EdgeShape, Entity, FaceId, Merge, Operand, Origin, Origins, PartError, RegionId,
};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::between::{outward_flat, read};
use crate::by_shell::touches_as_before;
use crate::error::{OffsetDefect, OffsetError};
use crate::join::Join;
use crate::shell::{Shelled, opened_a_line, plainly};

/// What [`Trace`](scx_brep::op::Trace) hears before a piece is cut out and shelled, before two pieces'
/// shells are put together, and before a piece is taken out of the walls that come near it.
const PIECE: &str = "shell of pieces: piece";
const JOINED: &str = "shell of pieces: joined";
const TAKEN_OUT: &str = "shell of pieces: taken out";

/// A body's shell so far, and the picks a wall of another piece covers.
pub(crate) struct Joined {
    pub(crate) done: Done<Shelled>,
    /// Whether a wall may have come to another piece or its opening.
    pub(crate) near: bool,
}

/// One piece of the body.
struct Piece {
    solid: Brep,
    /// From the body to it.
    cut: Changes,
    /// Its own picks.
    open: Vec<FaceId>,
}

/// The shell of `body`, a solid of two or more pieces, piece by piece (module docs); `None` for
/// one of a single piece. The picks are faces of `body`.
///
/// Everything done is on `budget`, the shells and the Booleans too.
///
/// # Errors
///
/// Those of the first piece that is refused; those of the Booleans; [`OffsetError::Exhausted`],
/// [`OffsetError::Stopped`].
pub(crate) fn shelled(
    body: &Brep,
    open: &[FaceId],
    (thickness, join): (Length, Join),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Joined>, OffsetError> {
    let mut lumps = Vec::new();
    for (i, r) in body.regions().enumerate() {
        // the space outside and one solid are what every solid has
        if i > 1 {
            read(budget, 1, cx.stop)?;
        }
        if r.is_solid() && !r.is_outside() {
            lumps.push(r.id());
        }
    }
    if lumps.len() < 2 {
        return Ok(None);
    }
    let Some(mut picks) = picks_of(body, open, budget, cx.stop)? else {
        return Ok(None);
    };
    let t = thickness.mm();
    let mut pieces = Vec::with_capacity(lumps.len());
    let mut roomy = false;
    for lump in lumps {
        cx.trace.event(Event::Phase(PIECE));
        // the cut goes over the whole body
        let all = body.faces().len() + body.edges().len() + body.vertices().len();
        read(budget, all, cx.stop)?;
        let (solid, cut) = body.part(&[lump], cx.doc).map_err(part_error)?;
        let open = picks.remove(&lump).unwrap_or_default();
        let piece = Piece { solid, cut, open };
        // a spline face that is a plane or a cylinder counts as one
        let plain = if t < 0.0 {
            plainly(&piece.solid, budget, cx)?
        } else {
            None
        };
        let solid = plain.as_ref().unwrap_or(&piece.solid);
        let full = t < 0.0 && stays_solid(solid, &piece.open, -t, budget, cx.stop)?;
        roomy |= !full;
        pieces.push((piece, full));
    }
    let mut row = Vec::with_capacity(pieces.len());
    let mut boxes = Vec::with_capacity(pieces.len());
    for (piece, full) in &pieces {
        let done = if *full && roomy {
            left_solid(piece)
        } else {
            cx.metered(budget, |cx| {
                crate::shell(&piece.solid, &piece.open, thickness, join, cx)
            })?
        };
        read(budget, done.body.faces().len(), cx.stop)?;
        boxes.push((piece.solid.bounding_box(), done.body.bounding_box()));
        // the piece has the body's ids, so this names what is the body's; what the piece has not is said once, below
        row.push(done);
    }
    // two and two, so that no wall is gone over more often than the pieces can be halved
    while row.len() > 1 {
        let mut joined = Vec::with_capacity(row.len().div_ceil(2));
        let mut rest = row.into_iter();
        while let Some(made) = rest.next() {
            joined.push(match rest.next() {
                Some(next) => {
                    cx.trace.event(Event::Phase(JOINED));
                    united(made, &next, budget, cx)?
                }
                None => made,
            });
        }
        row = joined;
    }
    let Some(mut made) = row.pop() else {
        return Ok(None);
    };
    let mut near = false;
    if t > 0.0 {
        for (i, (piece, _)) in pieces.iter().enumerate() {
            read(budget, boxes.len(), cx.stop)?;
            let own = boxes.get(i).and_then(|b| b.0);
            let reached = boxes
                .iter()
                .enumerate()
                .any(|(j, b)| j != i && meet(own, b.1));
            if reached {
                near = true;
                cx.trace.event(Event::Phase(TAKEN_OUT));
                made = without(made, &piece.solid, budget, cx)?;
            }
        }
    }
    if let Some((first, _)) = pieces.into_iter().next() {
        let pay = |n| read(budget, n, cx.stop);
        made.changes = first.cut.then_by(made.changes, &made.body, |o| o, pay)?;
    }
    touches_as_before(body, &made.body, &made.changes, budget, cx.stop)?;
    made.report = Report {
        work: budget.used(),
        ..made.report
    };
    Ok(Some(Joined { done: made, near }))
}

/// The picks by the lump each is a face of; `None` where a face of `body` has not material on one
/// side and space on the other.
fn picks_of(
    body: &Brep,
    open: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<BTreeMap<RegionId, Vec<FaceId>>>, OffsetError> {
    for f in body.faces() {
        read(budget, 1, stop)?;
        let [front, back] = f.record().sides.map(|s| solid_of(body, s));
        if front.is_some() == back.is_some() {
            return Ok(None);
        }
    }
    let mut picks: BTreeMap<RegionId, Vec<FaceId>> = BTreeMap::new();
    for &f in open {
        read(budget, 1, stop)?;
        let sides = body.face(f).map(|f| f.record().sides);
        let lump = sides.and_then(|s| s.into_iter().find_map(|s| solid_of(body, s)));
        if let Some(lump) = lump {
            picks.entry(lump).or_default().push(f);
        }
    }
    Ok(Some(picks))
}

/// The solid region shell `s` of `body` bounds.
fn solid_of(body: &Brep, s: scx_brep::ShellId) -> Option<RegionId> {
    let region = body.shell(s)?.region();
    region.is_solid().then(|| region.id())
}

fn part_error(e: PartError) -> OffsetError {
    match e {
        PartError::Unfinished(un) => OffsetError::Defect(OffsetDefect::Finish(un.cause)),
        PartError::TableFull(e) => OffsetError::Defect(OffsetDefect::Table(e)),
        // no space lies round a piece that fills another's hollow: the two share a face
        _ => OffsetError::NotSolid,
    }
}

/// `piece` as it is, its picks named as not opened, or with none the piece itself.
fn left_solid(piece: &Piece) -> Done<Shelled> {
    let mut report = Report::empty(0);
    report.warnings = (piece.open.iter())
        .map(|&f| Warning {
            entity: Entity::Face(f),
            kind: WarningKind::PickNotHonoured {
                why: NotHonoured::ShellWallsMeet,
            },
        })
        .collect();
    if piece.open.is_empty() {
        report
            .warnings
            .extend(piece.solid.lumps().map(|lump| Warning {
                entity: Entity::Region(lump),
                kind: WarningKind::CavityGone,
            }));
    }
    Done::new(piece.solid.clone(), Changes::default(), report)
}

/// The union of the shells `made` and `next` of two pieces, both with their changes from the body.
fn united(
    made: Done<Shelled>,
    next: &Done<Shelled>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let done = combined(&made.body, &next.body, BooleanOp::Union, budget, cx)?;
    let tool = Operand::from_raw(1);
    let mut report = Report::empty(0);
    for (from, said) in [(None, &made.report), (Some(tool), &next.report)] {
        // what is said of a pick, or of a piece left solid, is said of the body given
        let (given, found): (Vec<_>, Vec<_>) =
            (said.warnings.iter().copied()).partition(|w| of_the_body(w.kind));
        // the history is gone over for each
        let size = 1 + done.body.faces().len() + done.body.edges().len();
        read(budget, found.len().saturating_mul(size), cx.stop)?;
        report.warnings.extend(given);
        (report.warnings).extend(carried(&found, from, &done.changes, &done.body));
    }
    report.extend(done.report.kind());
    // put together first: an id of the body's that the first piece has not would count as gone
    let of_next = |x| origins_of(&next.changes, x);
    let changes = history(
        made.changes,
        done.changes,
        &done.body,
        of_next,
        budget,
        cx.stop,
    )?;
    Ok(Done::new(done.body, changes, report))
}

/// Whether a shell's warning names an entity of the body it was asked of.
const fn of_the_body(kind: WarningKind) -> bool {
    matches!(
        kind,
        WarningKind::PickNotHonoured { .. }
            | WarningKind::CavityGone
            | WarningKind::ThinBehindPick { .. }
    )
}

/// `made` less `piece`, which is a hollow of the shell.
fn without(
    made: Done<Shelled>,
    piece: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let done = combined(&made.body, piece, BooleanOp::Subtract, budget, cx)?;
    let own = |x| Origin::of(x).into_iter().collect();
    let changes = history(made.changes, done.changes, &done.body, own, budget, cx.stop)?;
    let report = made.report.then(done.report.kind());
    Ok(Done::new(done.body, changes, report))
}

/// The changes `first` and then those of a Boolean with the result `made`, whose tool's entities come
/// from what `of` says.
fn history(
    first: Changes,
    next: Changes,
    made: &Brep,
    of: impl Fn(Entity) -> Vec<Origin>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Changes, OffsetError> {
    let both = first.then_by(next, made, |o| o, |n| read(budget, n, stop))?;
    both.map_operand_origins_by(
        |_, x, pay| {
            let from = of(x);
            pay(from.len())?;
            Ok(from)
        },
        |n| read(budget, n, stop),
    )
}

/// The Boolean of two bodies on `budget`, refused where it opened a line they touch along.
fn combined(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, OffsetError> {
    read(budget, 0, cx.stop)?;
    let (before, noted) = (budget.used(), cx.scratch.charged());
    let done = cx
        .metered(budget, |cx| boolean(a, b, op, cx))
        .map_err(OffsetError::Boolean)?;
    let Report { work: told, .. } = done.report;
    budget.record(told.saturating_sub(budget.used() - before));
    let counted = cx.scratch.charged().saturating_sub(noted);
    cx.scratch.note_charged(told.saturating_sub(counted));
    if opened_a_line(&done) {
        uncontacted(&done).map_err(OffsetError::Boolean)?;
    }
    Ok(done)
}

/// What the entity `x` of a piece's shell comes from in the body, by the changes from the one to the
/// other.
fn origins_of(changes: &Changes, x: Entity) -> Vec<Origin> {
    fn of<I: Copy + Ord + Into<Entity>>(
        id: I,
        made: Option<&Origins>,
        merged: &[Merge<I>],
    ) -> Vec<Origin> {
        if let Some(made) = made {
            return made.iter().copied().collect();
        }
        let mut from: Vec<Origin> = Origin::of(id.into()).into_iter().collect();
        if let Ok(at) = merged.binary_search_by(|m| m.survivor.cmp(&id))
            && let Some(m) = merged.get(at)
        {
            from.extend(m.absorbed.iter().filter_map(|&a| Origin::of(a.into())));
            from.extend(&m.taken);
        }
        from
    }
    let (faces, edges, vertices) = (&changes.faces, &changes.edges, &changes.vertices);
    match x {
        Entity::Face(f) => of(f, faces.origins(f), &faces.merged),
        Entity::Edge(e) => of(e, edges.origins(e), &edges.merged),
        Entity::Vertex(v) => of(v, vertices.origins(v), &vertices.merged),
        Entity::Region(_) | Entity::Shell(_) => vec![Origin::Free],
    }
}

/// Whether the boxes meet; where one is not known they may.
fn meet(a: Option<Extent3d>, b: Option<Extent3d>) -> bool {
    let (Some(a), Some(b)) = (a, b) else {
        return true;
    };
    let (al, ah, bl, bh) = (a.min(), a.max(), b.min(), b.max());
    al.x <= bh.x && bl.x <= ah.x && al.y <= bh.y && bl.y <= ah.y && al.z <= bh.z && bl.z <= ah.z
}

/// Whether `solid` is proved to have no room inside a wall of `wall` (> 0) on every face but
/// `open`: a hollow there would be thinner than the resolution.
///
/// Take a direction along which the piece is at most two walls thick, such that no pick faces along it. From any
/// place in the piece, go both ways along it: each way leaves the piece through a face that stays,
/// and the two ways together are no longer than the piece is thick, so one of those faces is within the wall. Where the
/// picks all face to one side, going the other way is enough, if the piece is at most one
/// wall thick. The directions tried are the normals of its flat faces and, for each cylinder, one across it.
fn stays_solid(
    solid: &Brep,
    open: &[FaceId],
    wall: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let zone = solid.resolution().zone().mm();
    let mut tried: Vec<Vec3> = Vec::new();
    for f in solid.faces() {
        read(budget, 1, stop)?;
        let along = match f.surface() {
            Surface::Cylinder(c) => Some(Vec3::from(c.frame().x())),
            _ => outward_flat(f, budget, stop)?.map(|(_, n)| n),
        };
        let Some(n) = along else {
            continue;
        };
        read(budget, tried.len(), stop)?;
        if tried.iter().any(|m| m.cross(n).length() < PARALLEL) {
            continue;
        }
        tried.push(n);
        let (mut up, mut down) = (false, false);
        for &pick in open {
            read(budget, 1, stop)?;
            let Some(pick) = solid.face(pick) else {
                continue;
            };
            if let Surface::Cylinder(c) = pick.surface()
                && Vec3::from(c.frame().z()).cross(n).length() < PARALLEL
            {
                continue;
            }
            match outward_flat(pick, budget, stop)?.map(|(_, m)| m.dot(n)) {
                Some(d) if d.abs() < PARALLEL => {}
                Some(d) if d > 0.0 => up = true,
                Some(_) => down = true,
                None => (up, down) = (true, true),
            }
        }
        let most = match (up, down) {
            (false, false) => 2.0 * wall,
            (true, true) => continue,
            (true, false) | (false, true) => wall,
        };
        if thickness_along(solid, n, budget, stop)?.is_some_and(|w| w - most < zone) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The sine under which two directions are one here.
const PARALLEL: f64 = 1e-12;

/// How far `solid` reaches along the unit vector `n`, at most; `None` where that is not bounded.
///
/// A flat face, a cylinder and a cone are made of straight lines, so they reach farthest at their
/// edges.
fn thickness_along(
    solid: &Brep,
    n: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, OffsetError> {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut take = |at: f64, by: f64| {
        lo = lo.min(at - by);
        hi = hi.max(at + by);
    };
    let of = |p: Point3| (p - Point3::ORIGIN).dot(n);
    for v in solid.vertices() {
        read(budget, 1, stop)?;
        take(of(v.point()), 0.0);
    }
    let boxed = |b: Option<Extent3d>| {
        let b = b?;
        let (half, mid) = ((b.max() - b.min()) * 0.5, b.min().lerp(b.max(), 0.5));
        let by = half.x * n.x.abs() + half.y * n.y.abs() + half.z * n.z.abs();
        Some((of(mid), by))
    };
    for e in solid.edges() {
        read(budget, 1, stop)?;
        if let EdgeShape::Curve { curve, .. } = e.shape() {
            match curve {
                Curve::Line(_) => {}
                Curve::Circle(c) => {
                    let across = Vec3::from(c.frame().z()).cross(n).length();
                    take(of(c.frame().origin()), c.radius().mm() * across);
                }
                Curve::Nurbs(c) => {
                    read(budget, c.points().len(), stop)?;
                    for &[x, y, z] in c.points() {
                        take(of(Point3::new(x, y, z)), 0.0);
                    }
                }
                _ => match boxed(e.curve_box()) {
                    Some((at, by)) => take(at, by),
                    None => return Ok(None),
                },
            }
        }
    }
    for f in solid.faces() {
        read(budget, 1, stop)?;
        match f.surface() {
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) => {}
            Surface::Nurbs(s) => {
                let held = s.points().points();
                read(budget, held.len(), stop)?;
                for &[x, y, z] in held {
                    take(of(Point3::new(x, y, z)), 0.0);
                }
            }
            _ => match boxed(f.surface_box()) {
                Some((at, by)) => take(at, by),
                None => return Ok(None),
            },
        }
    }
    Ok((lo <= hi).then_some(hi - lo))
}
