// Written for solidcorex. Apache-2.0.
//! The shell (research 80 §6e, row `OF5`): [`shell`] hollows a solid into a wall of one
//! thickness, leaving some faces open, and [`offset_sheet`] moves every face of a body.
//!
//! **How.** The wall's other side is the body with every closed face offset by the
//! thickness and every open face left where it is: [`offset_faces`](crate::offset_faces) with [`Join`], so the
//! wall's other side is exact wherever the offset is, and refused wherever it is (a change
//! of topology is `TopologyChanges`). Where each open face is one plain face (one loop, no
//! seam or pole) on the same surface in both bodies, no two open faces meet,
//! and the offset kept the body's faces, the shell is written directly into the body's
//! draft:
//!
//! - **Inward** (a negative thickness): the body is the outside; the offset (the cavity) is
//!   copied in, each face's sides turned to face the material, its records lineage
//!   [`Origin::Offset`] of the face, edge or vertex it offsets.
//! - **Outward** (positive): the offset is copied in as the outside, and the body's own
//!   faces turn round to line the cavity.
//! - **Closed** (no open face): the lining is its own shell around a new void region.
//! - **Open faces**: the cavity reaches the outside through each open face, so each open
//!   face becomes its rim: it keeps its id, and gains the cavity's loop on its plane as a
//!   hole (inward), or takes the offset's loop as its outer loop and turns its own into the
//!   hole (outward).
//!
//! A rim is also written directly where the open face is a cap (one seam, one pole, one
//! circle) and its offset is a cap on the same surface and pole inside it: the rim is the
//! band between the two circles (research 74 §94, `CO14b`), as for a dome opened at its top.
//!
//! Otherwise (open faces that meet, a body of planes the offset built afresh, a direct write
//! the gate refuses as `TopologyChanges`) the shell is the Boolean of the
//! body and its offset (research 74 §93, `CO14`): the body less the cavity inward, the grown
//! body less the body outward, each open face the offset kept stated as lying on its offset.
//! Walls that just meet leave a flat cavity, a set of no volume: the shell is the body.
//!
//! **Topology changes** (research 74 §94, `CO13`). Where the offset itself refuses with
//! `TopologyChanges` or `ConePastApex`, an inward shell of a revolved or prism body that is
//! the intersection of its faces' sides is built from its plane section (`regions`): the body
//! less the closed faces' offset sides, by the Boolean. A face's surface collapsing (a round
//! the wall turns inside out) goes the same way, its convex rounds read by their support
//! lines (research 74 §95, `CO12b`); a cavity that vanishes there keeps the refusal.
//! A closed shell whose pockets' grown walls break through the body's own offset (a hole
//! beside a rim) is the body less its pockets' filled body moved in, less each pocket grown
//! out (`crate::features`, row PF1277), with either join. Anything else keeps the refusal.
//!
//! **Rounded wall** ([`Join::Round`], research 74 §95, `CO17`). The rounded offset adds faces
//! (tubes and balls where the offsets part), so the shell is always the Boolean of the body
//! and the offset. Where the offset refuses for a change of topology or a collapse, a prism
//! open only at its caps is shelled by its section's erosion (`regions`).
//!
//! **An open face smooth to a wall that stays** (#25032). The wall's offset, extended, ends
//! on the open face's surface where it reaches it: a capsule open at its dome keeps the dome
//! up to its inner wall. Open faces that meet on one stored sphere open as one face
//! ([`one_dome`]), so a split of the dome does not move the rim. Where the offset cannot
//! reach a flat open face, the wall ends in a flat face under the edge: the cavity steps
//! square up to the opening from the wall's offset, the lens the step cuts in the open face's
//! neighbour resolved by `scx_local`'s crossing (PF1283 to PF1285).
//!
//! The result passes the executive's gate (no loops crossing on a plane face, no two faces
//! passing through each other), so a cavity reaching through the outside is
//! `TopologyChanges`, never a self-crossing body. Two of the input's faces the wall keeps
//! as they were are not asked again (row `PF1445`): they crossed nowhere before the shell.
//!
//! **Wall room.** A wall that does not fit is [`OffsetError::WallTooThin`] with the largest
//! wall that does: a face's surface collapsing (a cylinder's radius) names that face and its
//! radius; a convex body of planes whose offsets miss each other gives the reach's overshoot.
//!
//! **Not built** (listed in research 80 `OF5 as built`): thin features (a pin thinner than
//! the wall taken off, shelled round and put back), a body already hollow, and everything
//! `offset_faces` refuses.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_boolean::{
    BooleanError, BooleanOp, Fact, Incidences, NoItems, boolean, boolean_given, manifold,
};
use scx_brep::op::{Cx, Done, NotHonoured, Report, Warning, WarningKind, record_owed};
use scx_brep::{
    Brep, Changes, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, FaceId, FaceRecord, Fin,
    LoopRecord, Origin, Origins, RegionId, ShellId, ShellRecord, UseGeom, VertexId,
};
use scx_local::{LocalCause, LocalError, LocalRefusal, ReplaceRefusal, ReplaceUnsupported};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_surface::{Definition, Surface};

use crate::consumed::shell_without_consumed;
use crate::drop::{dropped, hollow_dropped};
use crate::error::{
    OffsetDefect, OffsetError, OffsetFacesError, OffsetSurfaceError, OffsetUnsupported, ShellWhy,
};
use crate::join::{Join, Offset, Passed, gate_new, offset_body_by};
use crate::regions::{Route, by_regions};
use crate::terms::by_terms;
use crate::thin::shell_without_pins;

/// The result kind of [`shell`]: nothing is skipped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Shelled {}

/// The two shells every face of a solid lies between.
#[derive(Debug, Clone, Copy)]
struct Pair {
    /// The shell on the void side.
    void: ShellId,
    /// The shell on the solid side.
    solid: ShellId,
    /// The solid region.
    region: RegionId,
}

/// The shells every face of `body` lies between: one solid side and one void side, the same
/// pair for every face.
fn pair(body: &Brep) -> Result<Pair, OffsetError> {
    let solid = |s: ShellId| body.shell(s).is_some_and(|s| s.region().is_solid());
    let mut found: Option<Pair> = None;
    for face in body.faces() {
        let [front, back] = face.record().sides;
        let p = match (solid(front), solid(back)) {
            (false, true) => (back, front),
            (true, false) => (front, back),
            _ => return Err(OffsetError::NotSolid),
        };
        let region = body
            .shell(p.0)
            .map(|s| s.region().id())
            .ok_or(OffsetError::NotSolid)?;
        match found {
            None => {
                found = Some(Pair {
                    void: p.1,
                    solid: p.0,
                    region,
                });
            }
            Some(f) if f.solid == p.0 && f.void == p.1 => {}
            Some(_) => {
                return Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                    ShellWhy::Shells,
                )));
            }
        }
    }
    found.ok_or(OffsetError::NotSolid)
}

/// `body` hollowed into a wall of `thickness`, with the faces `open` left open (module
/// docs). A negative thickness puts the wall inside the body (the usual hollow), a positive
/// one outside it; `join` joins the wall's faces as [`offset_faces`](crate::offset_faces) does.
///
/// The work in the report is the offset's. Where the walls just meet (the cavity flat, no
/// thicker than the zone) and some face is open, the body is returned as it was and each open
/// face is named by a [`WarningKind::PickNotHonoured`] warning,
/// [`NotHonoured::ShellWallsMeet`] (07 §12 rule 4, row `PF3129`).
///
/// # Errors
///
/// - [`OffsetError::Thickness`] for a thickness not finite or within the resolution of zero;
///   [`OffsetError::OtherDocument`]; [`OffsetError::NotSolid`] for a body that is not one
///   solid; [`OffsetError::AllOpen`]; [`OffsetError::Faces`] for an open face not in the
///   body or given twice;
/// - [`OffsetError::WallTooThin`] when the wall does not fit, with the room it has (with no
///   face open, also a wall exactly as thick as the room: it would leave no cavity);
///   [`OffsetError::NoSolid`] when the cavity vanishes where the room is not measured (a
///   body that is not convex, or one read in a plane whose faces are not all planes: a
///   prism with an arc in its section, PF1699); [`OffsetError::VoidsTouch`] with no face
///   open, where a dome's inset ball would touch the main cavity at one point
///   ([`crate::thin`]);
/// - [`OffsetError::Unsupported`]: [`ShellWhy`], and every refusal of [`offset_faces`](crate::offset_faces)
///   (`TopologyChanges` among them, also for a cavity that reaches the outside);
/// - [`OffsetError::Exhausted`], [`OffsetError::Stopped`], [`OffsetError::Local`],
///   [`OffsetError::Defect`].
///
/// Before the faces are offset, the seam of each face that wraps about its axis is turned
/// clear of its loops, and turned back after on the faces the shell keeps ([`crate::seams`],
/// research 80 `SE1b`). Where that is refused and a seam's end may be the cause (the rim's
/// next vertex passes it, or the faces of its wrapping face no longer close or have no
/// section: a notch beside the seam, or under it), the shell is tried once more with the
/// seams turned clear of the features of their rims too; the first refusal stands if that one
/// is refused as well. A face kept whose seam ended on a feature keeps its turned seam. That
/// second try is the pin's own retry (`shell_brep_simple_reporting`, `Clearance::Features`
/// after `Clearance::Holes`), taken here only where a seam may cause the refusal; a shell it
/// builds owes [`Owed::PinRetry`], recorded on the result (RD51, PF1259). A shell built by a
/// route taken after the faces' offset refused owes [`Owed::ScxRetry`] (RD54, PF1221).
pub fn shell(
    body: &Brep,
    open: &[FaceId],
    thickness: Length,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let t = thickness.mm();
    if !t.is_finite() || t.abs() <= body.resolution().zone().mm() {
        return Err(OffsetError::Thickness { value: t });
    }
    if body.resolution() != cx.doc.resolution() {
        return Err(OffsetError::OtherDocument);
    }
    // A dome whose inset ball would touch the main cavity at one point, decided up front from
    // the geometry, as the pin's `shell_brep` (solidcraft#22788).
    if open.is_empty()
        && let Some((face, at)) = crate::thin::voids_touch(body, thickness)
    {
        return Err(OffsetError::VoidsTouch { face, at });
    }
    // A feature standing on an opened face that overhangs a face tangent to it would be held
    // only along a curve: refused by name, before the offset (the pin's #25732,
    // `crate::overhang`).
    if t < 0.0
        && !open.is_empty()
        && let Some(vertex) = crate::overhang::overhang_on_opening(body, open, cx)?
    {
        return Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
            ShellWhy::OverhangsRound { vertex },
        )));
    }
    let mark = cx.scratch.owed_mark();
    // A dome in several faces opens as one (`one_dome`).
    if let Some((whole, joined)) = one_dome(body, open, cx) {
        let left: Vec<FaceId> = open
            .iter()
            .copied()
            .filter(|&f| whole.face(f).is_some())
            .collect();
        let done = shell(&whole, &left, thickness, join, cx)?;
        let changes = joined.then(done.changes, &done.body, |o| o);
        return Ok(Done::new(done.body, changes, done.report));
    }
    let hollowed = |body: &Brep, cx: &mut Cx<'_>| hollow(body, open, thickness, join, cx);
    let on = |cleared: Option<crate::seams::Cleared>, cx: &mut Cx<'_>| match cleared {
        None => hollowed(body, cx),
        Some(cleared) => {
            let done = hollowed(&cleared.body, cx)?;
            Ok(crate::seams::back(cleared, done, cx))
        }
    };
    let refusal = match on(crate::seams::clear(body, cx), cx) {
        Err(e) if seam_may_cause(body, &e, |_| true) => e,
        done => return done.map(|done| owing(done, cx, mark)),
    };
    let Some(cleared) = crate::seams::clear_features(body, cx)
        .filter(|c| seam_may_cause(body, &refusal, |f| c.moved_end(f)))
    else {
        return Err(refusal);
    };
    // The pin's retry with the seams clear of their rims' features (RD51, PF1259): what it
    // builds owes `Owed::PinRetry`.
    match on(Some(cleared), cx) {
        Err(e) if e.kind() == ErrorKind::Cancelled => Err(e),
        Err(_) => Err(refusal),
        Ok(done) => {
            cx.scratch.owe(Owed::PinRetry, None);
            Ok(owing(done, cx, mark))
        }
    }
}

/// `done` with the retries noted since `mark` recorded on its body, and its warnings of
/// those a body could not hold.
fn owing(mut done: Done<Shelled>, cx: &mut Cx<'_>, mark: scx_brep::op::OwedMark) -> Done<Shelled> {
    done.changes = one_operand(core::mem::take(&mut done.changes));
    if let Some(warnings) = record_owed(&mut done.body, cx.scratch, mark) {
        done.report.warnings.extend(warnings);
        done.report.warnings.sort();
        done.report.warnings.dedup();
    }
    done
}

/// `made` noted as scx's own retry where it built ([`Owed::ScxRetry`], RD54, PF1221): a
/// route [`hollow`] took after the faces' offset refused, or the Boolean after the direct
/// writer's faces passed through each other. Removal (RD54): choose the route up front,
/// from the body and the wall, before any offset runs.
fn fell_back(
    made: Result<Done<Shelled>, OffsetError>,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    if made.is_ok() {
        cx.scratch.owe(Owed::ScxRetry, None);
    }
    made
}

/// `body` with the open faces that meet on one stored sphere merged into one, and the changes
/// of it; `None` where no two do. The wall's rim on an open sphere is where the wall's offset
/// meets it, wherever on the sphere that is, so a split of the dome must not decide it: with
/// the faces apart, the face the wall ends at would be the only one it is carried onto.
fn one_dome(body: &Brep, open: &[FaceId], cx: &Cx<'_>) -> Option<(Brep, Changes)> {
    let ball = |f: FaceId| {
        open.contains(&f)
            .then(|| body.face(f))
            .flatten()
            .map(scx_brep::Face::surface)
            .filter(|s| matches!(s, Surface::Sphere(_)))
    };
    let splits = open.iter().any(|&f| {
        ball(f).is_some_and(|s| {
            body.face(f).is_some_and(|face| {
                face.uses().any(|u| {
                    u.edge()
                        .fins()
                        .any(|fin| fin.face != f && ball(fin.face) == Some(s))
                })
            })
        })
    });
    if !splits {
        return None;
    }
    // The vertices the split leaves on the dome's rim go with it: left there, the wall's new
    // rim would have to pass them one by one.
    let split = |v: scx_brep::Vertex<'_>| {
        v.edges()
            .any(|e| e.fins().all(|fin| ball(fin.face).is_some()))
    };
    let kept: BTreeSet<EdgeId> = body
        .edges()
        .filter(|e| {
            let rim = e.fins().any(|fin| ball(fin.face).is_some());
            e.fins().any(|fin| ball(fin.face).is_none())
                && !(rim && (split(e.start()) || split(e.end())))
        })
        .map(scx_brep::Edge::id)
        .collect();
    let mut draft = body.edit();
    // Across the split first, so that the sphere's own seam is what is left where one edge of
    // several has to be: a seam that runs aslant, or ends on the wall's new rim, would be in
    // the rim's way.
    let mut merged = false;
    for e in body.edges().filter(|e| !kept.contains(&e.id())) {
        let across: Vec<Point2> = e
            .fins()
            .filter(|fin| ball(fin.face).is_some())
            .filter_map(|fin| body.face(fin.face))
            .flat_map(|f| f.uses().filter(|u| u.edge().id() == e.id()))
            .filter_map(|u| match u.geom() {
                UseGeom::Pcurve { curve, interval } => Some(curve.point(interval.mid())),
                UseGeom::Point(_) => None,
            })
            .collect();
        let seam = across
            .first()
            .is_some_and(|p| across.iter().any(|q| (*q - *p).length() > 1e-7));
        if !seam && draft.edge(e.id()).is_some() {
            merged |= draft.merge_faces_across(e.id(), &kept, cx.doc).is_ok();
        }
    }
    let healed = draft.heal(&kept, cx.doc).ok()?;
    if !merged && healed.faces.is_empty() {
        return None;
    }
    draft.finish(cx.doc).ok()
}

/// Whether `refusal` can come from where a seam of `body` ends: a seam's end passed on its
/// rim, or faces that no longer close or an edge with no section, where a wrapping face
/// that `turns` is named or bounds the edge.
fn seam_may_cause(body: &Brep, refusal: &OffsetError, turns: impl Fn(FaceId) -> bool) -> bool {
    let wraps = |f: FaceId| turns(f) && body.face(f).is_some_and(crate::seams::wraps);
    match refusal {
        OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(
            ReplaceRefusal::SeamPassed { .. },
        ))) => true,
        OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces }) => {
            faces.iter().any(|&f| wraps(f))
        }
        OffsetError::Local(LocalError::Unsupported(LocalCause::Replace(
            ReplaceUnsupported::Section { edge, .. },
        ))) => body
            .edge(*edge)
            .is_some_and(|e| e.fins().any(|fin| wraps(fin.face))),
        _ => false,
    }
}

/// [`shell`] past its argument checks and seam step.
pub(crate) fn hollow(
    body: &Brep,
    open: &[FaceId],
    thickness: Length,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let t = thickness.mm();
    let pair = pair(body)?;
    let mut opened: BTreeSet<FaceId> = BTreeSet::new();
    for &f in open {
        if body.face(f).is_none() {
            return Err(OffsetError::Faces(OffsetFacesError::NoFace { face: f }));
        }
        if !opened.insert(f) {
            return Err(OffsetError::Faces(OffsetFacesError::Repeated { face: f }));
        }
    }
    let asks: Vec<(FaceId, Length)> = body
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !opened.contains(f))
        .map(|f| (f, thickness))
        .collect();
    if asks.is_empty() {
        return Err(OffsetError::AllOpen);
    }
    // An inward wall past a round's radius drops the round from the cavity's source, decided
    // from the faces' closed forms (the pin's collapsed-face drop, the `drop` module).
    if t < 0.0 && join == Join::Extend {
        // A plane strip whose inset closes between its rails goes too (the pin's
        // `eliminated_strip`, PF1869: the `strip` module).
        let dropped = dropped(body, &asks, cx)?;
        if !dropped.is_empty() {
            return hollow_dropped(body, &opened, &dropped, thickness, cx);
        }
    }
    // An open face's step along a round run on past an edge whose offsets part: the cavity's
    // source is the body rewired as the offset's topology stands (the pin's open lens,
    // `crate::open_lens`), decided up front in closed form.
    let lensed = if join == Join::Extend {
        crate::open_lens::rewired(body, &opened, thickness, cx)?
    } else {
        None
    };
    let source = lensed.as_ref().unwrap_or(body);
    let other = match crate::join::offset_faces_opened(source, &asks, &opened, join, cx) {
        Ok(gated) => gated,
        // The walls just meet: the cavity is flat, a set of no volume, and the body less it
        // is the body (research 74 §93). With no face open there is no wall left but the
        // cavity's, so the body would come back unchanged: the wall is refused as the pin's
        // room test refuses it (`NoRoom`, `shell_wall_room` shows no cavity; PF1439).
        Err(OffsetError::Collapses { short }) if short <= body.resolution().zone().mm() => {
            if opened.is_empty() {
                return Err(wall(OffsetError::Collapses { short }, thickness));
            }
            // each face asked open is named: no geometry opens it (row `PF3129`)
            let mut report = Report::empty(0);
            report.warnings = opened
                .iter()
                .map(|&f| Warning {
                    entity: Entity::Face(f),
                    kind: WarningKind::PickNotHonoured {
                        why: NotHonoured::ShellWallsMeet,
                    },
                })
                .collect();
            return Ok(Done::new(body.clone(), Changes::default(), report));
        }
        // The offsets change the topology (a wall sealing below an opening, a cone past
        // its apex): a body that is the intersection of its faces' sides is shelled in one
        // plane (research 74 §94, `CO13`); any other keeps the refusal.
        // A rounded wall's cavity is the body's erosion: a prism's is its section's,
        // whatever the offsets do to the topology (research 74 §95, `CO17`).
        Err(e) if join == Join::Round => {
            let route = if reshapes(&e) || collapses(&e) {
                by_regions(body, &opened, t, Route::Erosion, cx)?
            } else {
                None
            };
            let made = match route {
                Some(done) => Ok(done),
                None => by_features(body, &opened, thickness, join, e, cx),
            };
            return fell_back(made, cx);
        }
        Err(e) if reshapes(&e) => {
            let made = match by_regions(
                body,
                &opened,
                t,
                Route::Sides {
                    empty_refuses: false,
                },
                cx,
            )? {
                Some(done) => Ok(done),
                // A boss the wall reaches through holds no cavity (research 80 `OF9`, `thin`);
                // a body with a concave edge is read as a union of terms of its sides
                // (research 80 `OF15`, `terms`).
                None => match shell_without_pins(body, &opened, thickness, cx)? {
                    Some(done) => Ok(done),
                    // A protrusion beyond a shoulder the wall consumes (`consumed`, the pin's
                    // regularized inner source).
                    None => match shell_without_consumed(body, &opened, thickness, cx)? {
                        Some(done) => Ok(done),
                        None => match by_terms(body, &opened, t, cx)? {
                            Some(done) => Ok(done),
                            // A pocket whose grown walls break through the body's own
                            // offset (`crate::features`, PF1277).
                            None => by_features(body, &opened, thickness, join, e, cx),
                        },
                    },
                },
            };
            return fell_back(made, cx);
        }
        // A face's surface collapses (a round turned inside out): a body that is the
        // intersection of its faces' sides, its rounds read by their support lines, drops
        // the face; a cavity that vanishes keeps the wall's refusal (research 74 §95,
        // `CO12b`).
        // A pin the wall collapses holds no cavity: the shell leaves it solid (research 80
        // `OF8`, `thin`).
        Err(e) if collapses(&e) => {
            let regions = by_regions(
                body,
                &opened,
                t,
                Route::Sides {
                    empty_refuses: true,
                },
                cx,
            )?;
            let done = match regions {
                Some(done) => Some(done),
                None => match shell_without_pins(body, &opened, thickness, cx)? {
                    Some(done) => Some(done),
                    None => shell_without_consumed(body, &opened, thickness, cx)?,
                },
            };
            return fell_back(done.ok_or_else(|| wall(e, thickness)), cx);
        }
        Err(e) => return Err(wall(e, thickness)),
    };
    // A cone's apex the wall moves away from its axis is capped by the ball about it (the
    // pin's extended offset's vertex caps, WR-531, `crate::apex`).
    // The body the offset's gate passed whole (row `PF2337`), where capping leaves the
    // offset as it is: a cap's faces are new and its cut splits the cone's.
    let crate::join::Gated {
        done: other,
        passed,
    } = other;
    let passed = if crate::apex::caps(body, &asks, join) {
        None
    } else {
        passed
    };
    let other =
        crate::apex::capped(body, &asks, join, other, cx).map_err(|e| wall(e, thickness))?;
    let work = other.report.work;
    // A rounded wall adds faces the direct writer does not copy: the Boolean takes it.
    if join == Join::Round {
        return by_boolean(body, &other, &opened, t, work, cx);
    }
    let Some(rims) = direct(body, &other, &opened, t < 0.0) else {
        return by_boolean(body, &other, &opened, t, work, cx);
    };
    let mut draft = body.edit();
    let copies = if t < 0.0 {
        inward(&mut draft, body, &other.body, &rims, pair)?
    } else {
        outward(&mut draft, body, &other.body, &rims, pair)?
    };
    let (made, changes) = draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
    // The body's faces other than the open ones are the wall's outer faces as they were
    // (`inward` and `outward` turn their sides only); the cavity's copies and the rims are new.
    let kept: BTreeSet<FaceId> = body
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !rims.contains_key(f))
        .collect();
    let gated = || {
        passed.map_or_else(BTreeSet::new, |p| {
            unchanged(&made, &other.body, &p, &copies)
        })
    };
    match gate_new(&made, &kept, gated, cx) {
        Ok(()) => Ok(Done::new(made, changes, Report::empty(work))),
        // The cavity's wall reaches past an open face (an L-block open at its step): the
        // direct write's faces pass through each other, and the Boolean is the shell's
        // definition (research 74 §94).
        Err(e) if e.changes_topology() => {
            fell_back(by_boolean(body, &other, &opened, t, work, cx), cx)
        }
        Err(e) => Err(e),
    }
}

/// How the direct writer makes an open face its rim.
#[derive(Debug, Clone)]
enum Rim {
    /// A plain face (one loop, no seam or pole): it gains the other body's loop as a hole.
    Hole,
    /// A cap on a surface closed in `u`, which the other body's cap on the same surface and
    /// pole lies inside: the rim is the band between their circles ([`Band`]).
    Band(Band),
}

/// The direct writer's open faces, each with how it becomes its rim.
type Rims = BTreeMap<FaceId, Rim>;

/// Which open faces the direct writer takes, and how; `None` when the shell is the Boolean
/// ([`by_boolean`]). It takes them when no two share an edge, the offset kept the body's faces
/// (or carried its rounds), and each lies on the same surface as its offset's face with both
/// plain (one loop, no seam or pole: [`Rim::Hole`]), or both caps of one seam and pole, the
/// inner inside the outer ([`Rim::Band`], research 74 §94, `CO14b`).
fn direct(
    body: &Brep,
    other: &Done<Offset>,
    opened: &BTreeSet<FaceId>,
    inward: bool,
) -> Option<Rims> {
    let ch = &other.changes.faces;
    let kept = |f: FaceId| ch.split_of(f).is_none() && ch.removed.binary_search(&f).is_err();
    // A round the offset carried (taken off, the rest moved, made again: `blends`) is gone
    // from the offset by its id and its new face is copied in like any other.
    let carried = |f: &scx_brep::Face<'_>| {
        ch.split_of(f.id()).is_none()
            && matches!(f.surface(), Surface::Procedural(p)
                if matches!(p.definition(), Definition::Blend(_)))
    };
    // The writer copies the offset in by the body's ids: every face kept or carried (a body
    // of planes offset by winding number is built afresh).
    if !body.faces().all(|f| kept(f.id()) || carried(&f)) {
        return None;
    }
    let other = &other.body;
    let mut rims = Rims::new();
    for &o in opened {
        let (own, top) = (body.face(o)?, other.face(o)?);
        // One loop, with no pole and no seam (an edge the face meets on both sides): the
        // other's loop as a hole would cut the pole off, or cross the seam.
        let plain = |f: &scx_brep::Face<'_>| {
            f.record().loops.len() == 1
                && f.uses().all(|u| {
                    let e = u.edge();
                    !matches!(e.shape(), EdgeShape::Collapsed)
                        && e.fins().filter(|x| x.face == f.id()).count() < 2
                })
        };
        let alone = own.uses().all(|u| {
            !u.edge()
                .fins()
                .any(|f| f.face != o && opened.contains(&f.face))
        });
        if own.surface() != top.surface() || !alone {
            return None;
        }
        let rim = if plain(&own) && plain(&top) {
            Rim::Hole
        } else {
            // The band is the outer cap less the inner: the body's face less the cavity's
            // inward, the grown face less the body's outward.
            let (outer, inner) = if inward {
                ((body, o), (other, o))
            } else {
                ((other, o), (body, o))
            };
            Rim::Band(band(outer, inner)?)
        };
        rims.insert(o, rim);
    }
    Some(rims)
}

/// A cap on a surface closed in `u`: a face of one loop of four uses, its seam twice (once
/// each way, at the two ends of `u`'s period), a pole, and a circle (a closed edge, straight
/// in uv at one `v`) running once round. In uv it is a rectangle, one side the pole.
#[derive(Debug, Clone, Copy)]
struct Cap {
    /// The positions in the loop of the pole's and the circle's uses.
    pole: usize,
    circle: usize,
    /// The seam.
    seam: EdgeId,
    /// The `v` of the pole and of the circle.
    pole_v: f64,
    circle_v: f64,
}

/// A use's ends in uv, in the loop's direction.
fn uv_ends(u: &EdgeUse) -> (Point2, Point2) {
    match &u.geom {
        UseGeom::Point(q) => (*q, *q),
        UseGeom::Pcurve { curve, interval } => {
            let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
            if u.sense == Sense::Forward {
                (a, b)
            } else {
                (b, a)
            }
        }
    }
}

/// Whether two uv numbers are the same, to a relative `1e-12`.
fn same(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-12 * (1.0 + a.abs().max(b.abs()))
}

/// Whether a use's image is straight in uv along one `v` (`along_v` false: its `v` is fixed)
/// or one `u` (`along_v` true: its `u` is fixed).
fn straight(u: &EdgeUse, along_v: bool) -> bool {
    let line = match &u.geom {
        UseGeom::Point(_) => true,
        UseGeom::Pcurve { curve, .. } => {
            matches!(
                curve,
                scx_curve::Curve2::Line(_) | scx_curve::Curve2::AngleLine(_)
            )
        }
    };
    let (a, b) = uv_ends(u);
    line && if along_v {
        same(a.x, b.x)
    } else {
        same(a.y, b.y)
    }
}

/// `face` of `body` read as a [`Cap`], when it is one.
fn cap(body: &Brep, face: FaceId) -> Option<Cap> {
    let f = body.face(face)?;
    let [l] = f.record().loops.as_slice() else {
        return None;
    };
    let [u0, u1, u2, u3] = l.uses.as_slice() else {
        return None;
    };
    let uses = [u0, u1, u2, u3];
    let at = |k: usize| uses.get(k % 4).copied();
    let s = (0..2).find(|&i| {
        at(i)
            .zip(at(i + 2))
            .is_some_and(|(a, b)| a.edge == b.edge && a.sense != b.sense)
    })?;
    let (ends_a, ends_b) = ((s + 1) % 4, (s + 3) % 4);
    let kind = |k: usize| {
        at(k)
            .and_then(|u| body.edge(u.edge))
            .map(scx_brep::Edge::shape)
    };
    let (pole, circle) = match (kind(ends_a)?, kind(ends_b)?) {
        (EdgeShape::Collapsed, EdgeShape::Curve { .. }) => (ends_a, ends_b),
        (EdgeShape::Curve { .. }, EdgeShape::Collapsed) => (ends_b, ends_a),
        _ => return None,
    };
    let (seam_use, other_use, pole_use, circle_use) = (at(s)?, at(s + 2)?, at(pole)?, at(circle)?);
    let seam = body.edge(seam_use.edge)?;
    let circle_edge = body.edge(circle_use.edge)?;
    let [c0, c1] = circle_edge.ends();
    // The seam is met only by this face, twice; the pole only once; the circle is closed.
    let only =
        |e: scx_brep::Edge<'_>, n: usize| e.fins().len() == n && e.fins().all(|x| x.face == face);
    if !only(seam, 2) || !only(body.edge(pole_use.edge)?, 1) || c0 != c1 {
        return None;
    }
    // A rectangle in uv: the seam's uses along one `u` each, the pole and circle along one
    // `v`, each use ending where the next starts.
    let closed = uses
        .iter()
        .zip(uses.iter().cycle().skip(1))
        .all(|(this, next)| {
            let (_, end) = uv_ends(this);
            let (start, _) = uv_ends(next);
            same(end.x, start.x) && same(end.y, start.y)
        });
    let sides = straight(seam_use, true)
        && straight(other_use, true)
        && straight(pole_use, false)
        && straight(circle_use, false);
    let (s_u, other_u) = (uv_ends(seam_use).0.x, uv_ends(other_use).0.x);
    if !closed || !sides || same(s_u, other_u) {
        return None;
    }
    Some(Cap {
        pole,
        circle,
        seam: seam.id(),
        pole_v: uv_ends(pole_use).0.y,
        circle_v: uv_ends(circle_use).0.y,
    })
}

/// The band an outer cap less an inner one leaves, on one surface: the outer's loop with its
/// pole's use replaced by the inner's circle run backwards, and the seam's uses narrowed to
/// run between the two circles.
#[derive(Debug, Clone)]
struct Band {
    /// The outer and inner caps.
    outer: Cap,
    inner: Cap,
    /// The narrowed seam: the outer seam's curve over this interval.
    interval: Extent1d,
    /// Whether the inner circle's vertex is at the interval's start (else the outer's is).
    inner_first: bool,
}

/// The band of `outer` less `inner` (each a body and face on one surface, checked by the
/// caller), when both are caps of the same seam and pole and the inner circle lies strictly
/// between the outer circle and the pole: on the outer seam's curve, within the resolution.
fn band(outer: (&Brep, FaceId), inner: (&Brep, FaceId)) -> Option<Band> {
    let (a, b) = (cap(outer.0, outer.1)?, cap(inner.0, inner.1)?);
    let (lo, hi) = if a.circle_v < a.pole_v {
        (a.circle_v, a.pole_v)
    } else {
        (a.pole_v, a.circle_v)
    };
    if !same(a.pole_v, b.pole_v)
        || b.circle_v <= lo
        || b.circle_v >= hi
        || same(b.circle_v, a.circle_v)
    {
        return None;
    }
    let seam = outer.0.edge(a.seam)?;
    let EdgeShape::Curve { curve, interval } = seam.shape() else {
        return None;
    };
    let face = outer.0.face(outer.1)?;
    let circle_use = face.record().loops.first()?.uses.get(a.circle)?;
    let pole_use = face.record().loops.first()?.uses.get(a.pole)?;
    let circle_vertex = outer.0.edge(circle_use.edge)?.ends()[0];
    let pole_vertex = outer.0.edge(pole_use.edge)?.ends()[0];
    // The outer seam runs from its circle's vertex to its pole.
    let [s0, s1] = seam.ends();
    let circle_at_start = match (
        s0 == circle_vertex,
        s1 == pole_vertex,
        s0 == pole_vertex,
        s1 == circle_vertex,
    ) {
        (true, true, _, _) => true,
        (_, _, true, true) => false,
        _ => return None,
    };
    let b_face = inner.0.face(inner.1)?;
    let b_circle = b_face.record().loops.first()?.uses.get(b.circle)?;
    let b_vertex = inner.0.vertex(inner.0.edge(b_circle.edge)?.ends()[0])?;
    let b_pole = inner
        .0
        .edge(b_face.record().loops.first()?.uses.get(b.pole)?.edge)?;
    let zone = outer.0.resolution().zone();
    let pole_point = outer.0.vertex(pole_vertex)?.point();
    if (inner.0.vertex(b_pole.ends()[0])?.point() - pole_point).length() > zone.mm() {
        return None;
    }
    let scx_curve::Inversion::Inside(foot) = curve.invert(b_vertex.point(), Some(interval)).ok()?
    else {
        return None;
    };
    if !foot.is_on(zone) || foot.at <= interval.min() || foot.at >= interval.max() {
        return None;
    }
    let (start, end) = if circle_at_start {
        (interval.min(), foot.at)
    } else {
        (foot.at, interval.max())
    };
    Some(Band {
        outer: a,
        inner: b,
        interval: Extent1d::new(start, end)?,
        inner_first: !circle_at_start,
    })
}

/// The shell as a Boolean of the body and its offset (`other`): the body less the cavity
/// inward, the grown body less the body outward. Each open face the offset kept lies on its
/// offset's face (left where it is), stated to the Boolean as a fact.
pub(crate) fn by_boolean(
    body: &Brep,
    other: &Done<Offset>,
    opened: &BTreeSet<FaceId>,
    t: f64,
    work: u64,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let other_changes = &other.changes;
    let ch = &other.changes.faces;
    let facts: Incidences = opened
        .iter()
        .filter(|&&o| {
            other.body.face(o).is_some()
                && ch.split_of(o).is_none()
                && ch.removed.binary_search(&o).is_err()
        })
        .map(|&o| Fact::FaceOnFace { a: o, b: o })
        .collect();
    let other = &other.body;
    let (a, b) = if t < 0.0 {
        (body, other)
    } else {
        (other, body)
    };
    let done =
        boolean_given(a, b, BooleanOp::Subtract, &facts, cx).map_err(OffsetError::Boolean)?;
    manifold(&done.body).map_err(OffsetError::Boolean)?;
    let changes = own_lineage(done.changes, &done.body, other_changes, t < 0.0);
    Ok(Done::new(
        done.body,
        changes,
        Report::empty(work.saturating_add(done.report.work)),
    ))
}

/// The changes of the shell's Boolean of the body and its offset (an edit of the body,
/// whose changes are `offset`) as the shell's own, a one-operand call's (PF1701): no origin
/// names an operand and no coincidence is listed. `made` is the Boolean's result.
///
/// Inward (`body_first`) the Boolean edits the body and takes the offset as its operand 1:
/// an entity it took from the offset is the offset of the body's entity it stands for
/// ([`offset_origins`]), as the direct writer declares its copies. Outward it edits the
/// offset and takes the body: its changes follow the offset's ([`Changes::then`]), and an
/// entity it took from the body is a piece of the body's entity of that id.
pub(crate) fn own_lineage(
    changes: Changes,
    made: &Brep,
    offset: &Changes,
    body_first: bool,
) -> Changes {
    let operand = |x: Entity| {
        if body_first {
            offset_origins(offset, x)
        } else {
            vec![Origin::of(x).unwrap_or(Origin::Free)]
        }
    };
    let changes = operands_as(changes, operand);
    if body_first {
        changes
    } else {
        offset.clone().then(changes, made, |o| o)
    }
}

/// `changes` with every origin naming an operand's entity `x` replaced by `as_own(x)`, and
/// no coincidence (an operand's entity found on the body's) listed.
pub(crate) fn operands_as(mut changes: Changes, as_own: impl Fn(Entity) -> Vec<Origin>) -> Changes {
    let own = |os: &mut Origins| {
        if os.iter().any(|o| matches!(o, Origin::Operand(..))) {
            let list = os
                .iter()
                .flat_map(|&o| match o {
                    Origin::Operand(_, x) => as_own(x),
                    o => vec![o],
                })
                .collect();
            *os = Origins::new(list);
        }
    };
    changes.faces.created.iter_mut().for_each(|(_, os)| own(os));
    changes.edges.created.iter_mut().for_each(|(_, os)| own(os));
    changes
        .vertices
        .created
        .iter_mut()
        .for_each(|(_, os)| own(os));
    changes.faces.coincident.clear();
    changes.edges.coincident.clear();
    changes.vertices.coincident.clear();
    changes
}

/// A shell's changes as a one-operand call's (PF1701). A route that builds the shell from
/// bodies of its own making (a cavity cut from the body by a Boolean, a part moved and put
/// back) may leave origins naming those bodies' entities as an operand's; the caller has
/// none of those bodies, so such an entity is new to it (`Free`). [`by_boolean`] names its
/// cavity's entities for what they stand for first ([`own_lineage`]).
fn one_operand(changes: Changes) -> Changes {
    operands_as(changes, |_| vec![Origin::Free])
}

/// What the offset's entity `x` stands for in the body it was offset from, as offsets: a
/// kept entity the body's of that id, a new one what it came from (`offset`, the offset's
/// changes).
pub(crate) fn offset_origins(offset: &Changes, x: Entity) -> Vec<Origin> {
    let made = match x {
        Entity::Face(f) => offset.faces.origins(f),
        Entity::Edge(e) => offset.edges.origins(e),
        Entity::Vertex(v) => offset.vertices.origins(v),
        Entity::Region(_) | Entity::Shell(_) => return vec![Origin::Free],
    };
    let Some(made) = made else {
        return vec![Origin::Offset(x)];
    };
    made.iter()
        .map(|&o| match o {
            Origin::Face(f) => Origin::Offset(Entity::Face(f)),
            Origin::Edge(e) => Origin::Offset(Entity::Edge(e)),
            Origin::Vertex(v) => Origin::Offset(Entity::Vertex(v)),
            Origin::Offset(e) => Origin::Offset(e),
            Origin::Operand(..) | Origin::Free => Origin::Free,
        })
        .collect()
}

/// The Boolean `a op b` for an offset or a shell, which is a manifold solid: a result with
/// an edge contact (an edge of more than two fins, D5) is refused by name (`BO31c`).
pub(crate) fn solid_boolean(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    let done = boolean(a, b, op, cx)?;
    manifold(&done.body)?;
    Ok(done)
}

/// The shell by the feature split (`crate::features`) where the offset's refusal `e` is a
/// change of topology; otherwise, or where the split declines, `e` as the wall's refusal.
fn by_features(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    thickness: Length,
    join: Join,
    e: OffsetError,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    if !matches!(
        e,
        OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })
    ) {
        return Err(wall(e, thickness));
    }
    crate::features::shell_by_features(body, opened, thickness, join, cx)?
        .ok_or_else(|| wall(e, thickness))
}

/// Whether the offset's refusal is a change of topology the plane reading may settle.
fn reshapes(e: &OffsetError) -> bool {
    matches!(
        e,
        OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })
            | OffsetError::WallsTouch { .. }
            | OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(
                ReplaceRefusal::ConePastApex { .. }
            )))
    )
}

/// Whether the offset's refusal is a face's surface collapsing (a round's radius, a
/// cylinder's), which the plane reading may settle by dropping the face.
pub(crate) const fn collapses(e: &OffsetError) -> bool {
    matches!(
        e,
        OffsetError::Faces(OffsetFacesError::Face {
            cause: OffsetSurfaceError::Collapses { .. },
            ..
        })
    )
}

/// The offset's refusal as the shell's: a collapse is the wall's room.
pub(crate) fn wall(e: OffsetError, thickness: Length) -> OffsetError {
    let asked = Length::from_mm(thickness.mm().abs());
    match e {
        OffsetError::Collapses { short } => OffsetError::WallTooThin {
            face: None,
            room: Length::from_mm((asked.mm() - short).max(0.0)),
            asked,
        },
        OffsetError::Faces(OffsetFacesError::Face {
            face,
            cause: OffsetSurfaceError::Collapses { at, .. },
        }) => OffsetError::WallTooThin {
            face: Some(face),
            room: Length::from_mm(at.abs()),
            asked,
        },
        other => other,
    }
}

/// Where a copied face's sides go: the shell for its old void side and for its old solid
/// side.
#[derive(Debug, Clone, Copy)]
struct Turn {
    void: ShellId,
    solid: ShellId,
}

/// The two shells the lining's sides go to: the body's own when the cavity reaches the
/// outside through an open face; a new shell of the solid and a new void region's shell
/// when it is closed. Returns (material side, cavity side).
fn lining(draft: &mut Draft, pair: Pair, closed: bool) -> Result<(ShellId, ShellId), OffsetError> {
    if !closed {
        return Ok((pair.solid, pair.void));
    }
    let table = |e| OffsetError::Defect(OffsetDefect::Table(e));
    let material = draft
        .add_shell(ShellRecord::new(pair.region))
        .map_err(table)?;
    let void = draft.add_region(false).map_err(table)?;
    let cavity = draft.add_shell(ShellRecord::new(void)).map_err(table)?;
    Ok((material, cavity))
}

/// The inward shell: `cavity` copied in, turned to face the material, and each open face
/// given the cavity's loop on it as a hole, or cut to its band. Returns the copies' ids.
fn inward(
    draft: &mut Draft,
    body: &Brep,
    cavity: &Brep,
    rims: &Rims,
    pair: Pair,
) -> Result<Copied, OffsetError> {
    let (material, hollow) = lining(draft, pair, rims.is_empty())?;
    // The cavity's old void side faces the wall's material now; its solid side the hollow.
    let turn = Turn {
        void: material,
        solid: hollow,
    };
    let faces: Vec<FaceId> = cavity
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !rims.contains_key(f))
        .collect();
    let Copied { edges, faces } = copy_in(draft, body, cavity, &faces, &[], turn)?;
    for (&o, rim) in rims {
        let (Some(rim_face), Some(top)) = (body.face(o), cavity.face(o)) else {
            continue;
        };
        if let Rim::Band(band) = rim {
            let own = |e: EdgeId| Some(e);
            let copied = |e: EdgeId| edges.get(&e).copied();
            write_band(draft, o, band, (body, &own), (cavity, &copied), band.outer)?;
            continue;
        }
        if rim_face.surface() != top.surface() || top.record().loops.len() != 1 {
            return Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                ShellWhy::RimSplits { face: o },
            )));
        }
        let hole = top
            .record()
            .loops
            .first()
            .map(|l| reversed(&remapped(l, &edges)))
            .ok_or(OffsetError::Defect(OffsetDefect::Geometry))?;
        add_fins(draft, o, &hole);
        let rec = draft
            .face_mut(o)
            .ok_or(OffsetError::Defect(OffsetDefect::Geometry))?;
        rec.loops.push(hole);
    }
    Ok(Copied { edges, faces })
}

/// An edge map into the draft: the body's own edges map to themselves, a copied body's to
/// their copies.
type Ids<'m> = &'m dyn Fn(EdgeId) -> Option<EdgeId>;

/// Writes `band` into the open face `o`: its loop is the outer cap's, the pole's use replaced
/// by the inner circle's run backwards and the seam's uses narrowed to the band; the face's
/// seam (the body's, `own.seam`) takes the outer seam's curve over the band and ends at the
/// two circles' vertices; the body's pole edge and vertex go. `outer` and `inner` are each a
/// body and its edges' ids in the draft; `own` is the body's own cap of `o`.
fn write_band(
    draft: &mut Draft,
    o: FaceId,
    band: &Band,
    outer: (&Brep, Ids<'_>),
    inner: (&Brep, Ids<'_>),
    own: Cap,
) -> Result<(), OffsetError> {
    let bad = || OffsetError::Defect(OffsetDefect::Geometry);
    let a_loop = outer
        .0
        .face(o)
        .and_then(|f| f.record().loops.first().cloned())
        .ok_or_else(bad)?;
    let b_circle = inner
        .0
        .face(o)
        .and_then(|f| {
            f.record()
                .loops
                .first()?
                .uses
                .get(band.inner.circle)
                .cloned()
        })
        .ok_or_else(bad)?;
    let mapped = |u: &EdgeUse, ids: Ids<'_>| -> Result<EdgeUse, OffsetError> {
        let mut c = EdgeUse::new(ids(u.edge).ok_or_else(bad)?, u.sense, u.geom.clone());
        c.bound.clone_from(&u.bound);
        Ok(c)
    };
    let mut uses = Vec::with_capacity(4);
    for (k, u) in a_loop.uses.iter().enumerate() {
        uses.push(if k == band.outer.pole {
            let c = mapped(&b_circle, inner.1)?;
            let mut r = EdgeUse::new(c.edge, c.sense.reversed(), c.geom);
            r.bound = c.bound;
            r
        } else if u.edge == band.outer.seam {
            let geom = match &u.geom {
                UseGeom::Pcurve { curve, .. } => UseGeom::Pcurve {
                    curve: curve.clone(),
                    interval: band.interval,
                },
                UseGeom::Point(_) => return Err(bad()),
            };
            let mut c = EdgeUse::new(own.seam, u.sense, geom);
            c.bound.clone_from(&u.bound);
            c
        } else {
            mapped(u, outer.1)?
        });
    }
    let r = LoopRecord::new(uses);
    // The seam's new geometry: the outer seam's curve over the band, between the circles.
    let seam = outer.0.edge(band.outer.seam).ok_or_else(bad)?;
    let circle_of = |l: &LoopRecord, k: usize| l.uses.get(k).map(|u| u.edge);
    let a_circle = circle_of(&a_loop, band.outer.circle)
        .and_then(outer.1)
        .and_then(|e| draft.edge(e))
        .map(|e| e.ends()[0])
        .ok_or_else(bad)?;
    let b_vertex = inner.1(b_circle.edge)
        .and_then(|e| draft.edge(e))
        .map(|e| e.ends()[0])
        .ok_or_else(bad)?;
    let EdgeShape::Curve { curve, .. } = seam.shape() else {
        return Err(bad());
    };
    let shape = EdgeShape::Curve {
        curve: curve.clone(),
        interval: band.interval,
    };
    let ends = if band.inner_first {
        [b_vertex, a_circle]
    } else {
        [a_circle, b_vertex]
    };
    let accuracy = seam.geometry().accuracy.clone();
    // The face's old fins go; the body's pole edge and vertex with them.
    let old: Vec<LoopRecord> = draft
        .face(o)
        .map(|f| f.record().loops.clone())
        .ok_or_else(bad)?;
    let pole = old
        .first()
        .and_then(|l| l.uses.get(own.pole))
        .map(|u| u.edge)
        .ok_or_else(bad)?;
    for u in old.iter().flat_map(|l| &l.uses) {
        if let Some(adj) = draft.adjacency_mut(u.edge) {
            adj.fins.retain(|f| f.face != o);
        }
    }
    let pole_vertex = draft.edge(pole).map(|e| e.ends()[0]).ok_or_else(bad)?;
    draft.remove_edge(pole);
    draft.remove_vertex(pole_vertex);
    let geom = draft.edge_mut(own.seam).ok_or_else(bad)?;
    geom.shape = shape;
    geom.ends = ends;
    geom.accuracy = accuracy;
    add_fins(draft, o, &r);
    draft.face_mut(o).ok_or_else(bad)?.loops = vec![r];
    Ok(())
}

/// The outward shell: `grown` copied in as the outside, the body's faces turned round to
/// line the cavity, and each open face given the grown face's loop as its outer loop and its
/// own loop, reversed, as the hole, or cut to its band. Returns the copies' ids.
fn outward(
    draft: &mut Draft,
    body: &Brep,
    grown: &Brep,
    rims: &Rims,
    pair: Pair,
) -> Result<Copied, OffsetError> {
    let (material, hollow) = lining(draft, pair, rims.is_empty())?;
    for face in body.faces() {
        if rims.contains_key(&face.id()) {
            continue;
        }
        let rec = draft
            .face_mut(face.id())
            .ok_or(OffsetError::Defect(OffsetDefect::Geometry))?;
        for side in &mut rec.sides {
            *side = if *side == pair.void { material } else { hollow };
        }
    }
    let turn = Turn {
        void: pair.void,
        solid: pair.solid,
    };
    let faces: Vec<FaceId> = grown
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !rims.contains_key(f))
        .collect();
    let holes: Vec<FaceId> = rims
        .iter()
        .filter(|(_, r)| matches!(r, Rim::Hole))
        .map(|(&o, _)| o)
        .collect();
    let Copied { edges, faces } = copy_in(draft, body, grown, &faces, &holes, turn)?;
    for (&o, rim) in rims {
        let (Some(own), Some(top)) = (body.face(o), grown.face(o)) else {
            continue;
        };
        if let Rim::Band(band) = rim {
            let copied = |e: EdgeId| edges.get(&e).copied();
            let own_ids = |e: EdgeId| Some(e);
            write_band(
                draft,
                o,
                band,
                (grown, &copied),
                (body, &own_ids),
                band.inner,
            )?;
            continue;
        }
        if own.surface() != top.surface()
            || own.record().loops.len() != 1
            || top.record().loops.len() != 1
        {
            return Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                ShellWhy::RimSplits { face: o },
            )));
        }
        let (Some(outer), Some(inner)) = (top.record().loops.first(), own.record().loops.first())
        else {
            continue;
        };
        let outer = remapped(outer, &edges);
        let hole = reversed(inner);
        // The old loop's fins turn with it; the outer loop's edges are new.
        for u in &inner.uses {
            if let Some(adj) = draft.adjacency_mut(u.edge) {
                for fin in &mut adj.fins {
                    if fin.face == o {
                        fin.sense = fin.sense.reversed();
                    }
                }
            }
        }
        add_fins(draft, o, &outer);
        let rec = draft
            .face_mut(o)
            .ok_or(OffsetError::Defect(OffsetDefect::Geometry))?;
        rec.loops = vec![outer, hole];
    }
    Ok(Copied { edges, faces })
}

/// Copies `faces` of `from` (an offset of `body`, its topology kept) into `draft` with their
/// edges and vertices, and the edges of `rims`' loops, each side sent by `turn`, each record
/// declared an offset of `body`'s entity of the same id. Returns the copies' ids.
fn copy_in(
    draft: &mut Draft,
    body: &Brep,
    from: &Brep,
    faces: &[FaceId],
    rims: &[FaceId],
    turn: Turn,
) -> Result<Copied, OffsetError> {
    let table = |e| OffsetError::Defect(OffsetDefect::Table(e));
    let lineage = |e| OffsetError::Defect(OffsetDefect::Lineage(e));
    let mut wanted: BTreeSet<EdgeId> = BTreeSet::new();
    for &f in faces.iter().chain(rims) {
        if let Some(face) = from.face(f) {
            wanted.extend(face.uses().map(|u| u.edge().id()));
        }
    }
    let mut vertices: BTreeMap<VertexId, VertexId> = BTreeMap::new();
    let mut edges: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    for &e in &wanted {
        let Some(edge) = from.edge(e) else { continue };
        let mut ends = edge.ends();
        for v in &mut ends {
            if let Some(&n) = vertices.get(v) {
                *v = n;
                continue;
            }
            let rec = from
                .vertex(*v)
                .map(|x| x.record().clone())
                .ok_or(OffsetError::Defect(OffsetDefect::Geometry))?;
            let n = draft.add_vertex(rec).map_err(table)?;
            if body.vertex(*v).is_some() {
                draft
                    .derive(n, Origin::Offset(Entity::Vertex(*v)))
                    .map_err(lineage)?;
            }
            vertices.insert(*v, n);
            *v = n;
        }
        let geom = edge.geometry();
        let mut copy = EdgeGeom::new(geom.shape.clone(), ends);
        copy.accuracy.clone_from(&geom.accuracy);
        let n = draft.add_edge(copy).map_err(table)?;
        if body.edge(e).is_some() {
            draft
                .derive(n, Origin::Offset(Entity::Edge(e)))
                .map_err(lineage)?;
        }
        edges.insert(e, n);
    }
    let solid = |s: ShellId| from.shell(s).is_some_and(|s| s.region().is_solid());
    let mut copies: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for &f in faces {
        let Some(face) = from.face(f) else { continue };
        let rec = face.record();
        let side = |s: ShellId| if solid(s) { turn.solid } else { turn.void };
        let sides = [side(rec.sides[0]), side(rec.sides[1])];
        let loops = rec.loops.iter().map(|l| remapped(l, &edges)).collect();
        let n = draft
            .add_face(FaceRecord::new(rec.surface.clone(), sides, loops))
            .map_err(table)?;
        if body.face(f).is_some() {
            draft
                .derive(n, Origin::Offset(Entity::Face(f)))
                .map_err(lineage)?;
        }
        copies.insert(f, n);
    }
    Ok(Copied {
        edges,
        faces: copies,
    })
}

/// What [`copy_in`] copied: each edge and face of the copied body, by its id there, with its
/// copy's id in the draft.
struct Copied {
    edges: BTreeMap<EdgeId, EdgeId>,
    faces: BTreeMap<FaceId, FaceId>,
}

/// The faces of `made` copied from `from` ([`Copied`]) that are faces of the body the
/// offset's gate passed whole (`passed`, of `from`'s ids) by identity, so that no two of them
/// pass through each other (row `PF2337`, ruled 12-08): the same surface object (an analytic
/// surface the same value, a net the same allocation), the same loops (each use's edge the
/// copy of the gated face's edge, its sense, pcurve and interval the same) and the same trim
/// edges (curve, accuracy and end vertices the same). The gate asked every pair of the gated
/// body's faces within the coincidence reach at its size, or decided it by construction; a
/// pair of such copies is the same two point sets with the same shared edges and corners, in a
/// body at least as large (checked: a shell holds its cavity), whose reach is no smaller, so
/// it holds no crossing the shell's gate could find. Nothing here reads a distance or a
/// tolerance: any face a step after the gate touched (`read_nets::back`, a rim, a cap) is
/// left out and stays asked.
fn unchanged(made: &Brep, from: &Brep, passed: &Passed, copies: &Copied) -> BTreeSet<FaceId> {
    let gated = match passed {
        Passed::Result => from,
        Passed::Before(b) => b,
    };
    let size = |b: &Brep| {
        b.bounding_box().map(|e| {
            [e.min(), e.max()]
                .iter()
                .flat_map(|p| [p.x, p.y, p.z])
                .fold(0.0, |m: f64, x| m.max(x.abs()))
        })
    };
    // The coincidence reach grows with the body's largest coordinate (`scx_check`'s `pair`).
    match (size(gated), size(made)) {
        (Some(g), Some(m)) if g <= m => {}
        _ => return BTreeSet::new(),
    }
    let same_vertex = |g: VertexId, m: VertexId| match (gated.vertex(g), made.vertex(m)) {
        (Some(g), Some(m)) => g.record() == m.record(),
        _ => false,
    };
    let same_edge = |g: EdgeId, m: EdgeId| {
        if copies.edges.get(&g) != Some(&m) {
            return false;
        }
        let (Some(ge), Some(me)) = (gated.edge(g), made.edge(m)) else {
            return false;
        };
        let (gg, mg) = (ge.geometry(), me.geometry());
        gg.shape == mg.shape
            && gg.accuracy == mg.accuracy
            && gg
                .ends
                .iter()
                .zip(&mg.ends)
                .all(|(&a, &b)| same_vertex(a, b))
    };
    let same_loop = |g: &LoopRecord, m: &LoopRecord| {
        g.uses.len() == m.uses.len()
            && g.uses.iter().zip(&m.uses).all(|(a, b)| {
                a.sense == b.sense
                    && a.geom == b.geom
                    && a.bound == b.bound
                    && same_edge(a.edge, b.edge)
            })
    };
    copies
        .faces
        .iter()
        .filter(|&(&g, &m)| {
            let (Some(gf), Some(mf)) = (gated.face(g), made.face(m)) else {
                return false;
            };
            let (gr, mr) = (gf.record(), mf.record());
            same_surface(&gr.surface, &mr.surface)
                && gr.loops.len() == mr.loops.len()
                && gr.loops.iter().zip(&mr.loops).all(|(a, b)| same_loop(a, b))
        })
        .map(|(_, &m)| m)
        .collect()
}

/// Whether `a` and `b` are the same surface object: an analytic surface the same value, a
/// net or definition the same allocation.
fn same_surface(a: &Surface, b: &Surface) -> bool {
    match (a, b) {
        (Surface::Nurbs(x), Surface::Nurbs(y)) => Arc::ptr_eq(x, y),
        (Surface::Procedural(x), Surface::Procedural(y)) => Arc::ptr_eq(x, y),
        (Surface::Nurbs(_) | Surface::Procedural(_), _)
        | (_, Surface::Nurbs(_) | Surface::Procedural(_)) => false,
        _ => a == b,
    }
}

/// `l` with its edges sent by `edges` (an edge not in it kept).
fn remapped(l: &LoopRecord, edges: &BTreeMap<EdgeId, EdgeId>) -> LoopRecord {
    LoopRecord::new(
        l.uses
            .iter()
            .map(|u| {
                let mut c = EdgeUse::new(
                    edges.get(&u.edge).copied().unwrap_or(u.edge),
                    u.sense,
                    u.geom.clone(),
                );
                c.bound.clone_from(&u.bound);
                c
            })
            .collect(),
    )
}

/// `l` run the other way: its uses in reverse order, each sense turned. A use's pcurve and
/// interval are kept, since a reversed use runs its pcurve from the interval's end.
fn reversed(l: &LoopRecord) -> LoopRecord {
    LoopRecord::new(
        l.uses
            .iter()
            .rev()
            .map(|u| {
                let mut c = EdgeUse::new(u.edge, u.sense.reversed(), u.geom.clone());
                c.bound.clone_from(&u.bound);
                c
            })
            .collect(),
    )
}

/// A fin of face `f` on each edge of `l`, for a loop written into a face that is already
/// in the draft.
fn add_fins(draft: &mut Draft, f: FaceId, l: &LoopRecord) {
    for u in &l.uses {
        if let Some(adj) = draft.adjacency_mut(u.edge) {
            adj.fins.push(Fin::new(f, u.sense));
        }
    }
}

/// Every face of `body` moved by `distance`: for a solid, away from the material on every
/// face ([`offset_faces`](crate::offset_faces) of all of them, joined by `join`); for a sheet of one plane face,
/// along its natural normal, its edges and vertices with it. (Not [`offset_sheets`](crate::offset_sheets),
/// which copies a body's faces out as a stitched sheet.)
///
/// # Errors
///
/// As [`offset_faces`](crate::offset_faces) for a solid; for a sheet, [`OffsetError::Thickness`] for a distance
/// not finite, [`OffsetUnsupported::Sheet`] ([`SheetWhy`](crate::SheetWhy)) for a sheet of several faces or a face not on a
/// plane, [`OffsetError::Defect`].
pub fn offset_sheet(
    body: &Brep,
    distance: Length,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    match pair(body) {
        // The seams of the wrapping faces turned clear of their loops first, and turned
        // back after where the offset kept the face (research 80 `SE1b`).
        Ok(_) => {
            let mark = cx.scratch.owed_mark();
            let made = match crate::seams::clear(body, cx) {
                None => {
                    let asks: Vec<(FaceId, Length)> =
                        body.faces().map(|f| (f.id(), distance)).collect();
                    let done = offset_body_by(body, &asks, join, cx)?;
                    crate::apex::capped(body, &asks, join, done, cx)
                }
                Some(cleared) => {
                    let asks: Vec<(FaceId, Length)> =
                        cleared.body.faces().map(|f| (f.id(), distance)).collect();
                    let done = offset_body_by(&cleared.body, &asks, join, cx)?;
                    let done = crate::apex::capped(&cleared.body, &asks, join, done, cx)?;
                    Ok(crate::seams::back(cleared, done, cx))
                }
            };
            // The join's retries (RD54) recorded on the result.
            made.map(|mut done| {
                if let Some(warnings) = record_owed(&mut done.body, cx.scratch, mark) {
                    done.report.warnings.extend(warnings);
                    done.report.warnings.sort();
                    done.report.warnings.dedup();
                }
                done
            })
        }
        Err(OffsetError::NotSolid) => {
            let d = distance.mm();
            if !d.is_finite() {
                return Err(OffsetError::Thickness { value: d });
            }
            if body.resolution() != cx.doc.resolution() {
                return Err(OffsetError::OtherDocument);
            }
            let face = crate::thicken::one_plane(body)?;
            let n = face.1;
            let mut draft = body.edit();
            draft
                .transform(&scx_num::math::Affine::translation(n * d), cx.doc)
                .map_err(|e| OffsetError::Defect(OffsetDefect::Transform(e)))?;
            let (made, changes) = draft
                .finish(cx.doc)
                .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
            Ok(Done::new(made, changes, Report::empty(0)))
        }
        Err(e) => Err(e),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::Frame;

    #[test]
    fn a_surface_is_the_same_object_by_value_or_by_allocation_never_by_equal_nets() {
        let plane = scx_surface::Plane::new(Frame::WORLD);
        let moved = plane.offset(Length::from_mm(1e-9)).unwrap().0;
        assert!(same_surface(&Surface::Plane(plane), &Surface::Plane(plane)));
        assert!(!same_surface(
            &Surface::Plane(plane),
            &Surface::Plane(moved)
        ));
        let over = Extent2d::from_corners(Point2::new(0.0, 0.0), Point2::new(1.0, 1.0)).unwrap();
        let net = Arc::new(Surface::Plane(plane).to_nurbs(&over).unwrap());
        let a = Surface::Nurbs(Arc::clone(&net));
        // The same net, a second allocation: equal, but not the same object.
        let b = Surface::Nurbs(Arc::new((*net).clone()));
        assert!(same_surface(&a, &a.clone()));
        assert_eq!(a, b);
        assert!(!same_surface(&a, &b));
        assert!(!same_surface(&a, &Surface::Plane(plane)));
    }

    #[test]
    fn a_cavity_s_copies_of_the_gated_offset_are_its_faces_but_one_whose_surface_moved() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let body = scx_make::block(&Frame::WORLD, [20.0, 16.0, 10.0].map(Length::from_mm), cx)
            .unwrap()
            .body;
        let top = body
            .faces()
            .find(|f| f.bounding_box().unwrap().min().z > 9.0)
            .unwrap()
            .id();
        let opened = BTreeSet::from([top]);
        let asks: Vec<(FaceId, Length)> = body
            .faces()
            .map(scx_brep::Face::id)
            .filter(|&f| f != top)
            .map(|f| (f, Length::from_mm(-2.0)))
            .collect();
        let gated =
            crate::join::offset_faces_opened(&body, &asks, &opened, Join::Extend, cx).unwrap();
        // A block's cavity is gated as it stands.
        assert!(matches!(gated.passed, Some(Passed::Result)));
        let other = gated.done;
        let rims = direct(&body, &other, &opened, true).unwrap();
        let mut draft = body.edit();
        let copies = inward(&mut draft, &body, &other.body, &rims, pair(&body).unwrap()).unwrap();
        let (made, _) = draft.finish(cx.doc).unwrap();
        let all: BTreeSet<FaceId> = copies.faces.values().copied().collect();
        assert_eq!(all.len(), 5);
        assert_eq!(unchanged(&made, &other.body, &Passed::Result, &copies), all);
        // Had the gate passed a body with one face a nanometre off (a step after it moved
        // that face), that face's copy is asked again; no distance lets it through.
        let (&f, &copy) = copies.faces.iter().next().unwrap();
        let mut edit = other.body.edit();
        edit.edit_face(f, |r| {
            if let Surface::Plane(p) = &r.surface {
                r.surface = Surface::Plane(p.offset(Length::from_mm(1e-9)).unwrap().0);
            }
        })
        .unwrap();
        let (before, _) = edit.finish(cx.doc).unwrap();
        let mut rest = all.clone();
        rest.remove(&copy);
        assert_eq!(
            unchanged(&made, &other.body, &Passed::Before(before), &copies),
            rest
        );
    }
}
