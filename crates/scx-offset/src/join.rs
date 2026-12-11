// Written for solidcorex. Apache-2.0.
//! The offset executive (research 80 §6d, row `OF3a`): [`offset_faces`] offsets a body's
//! faces, a distance per face, and joins them by [`Join::Extend`] or [`Join::Round`].
//!
//! **Steps.**
//!
//! 1. Each asked face's surface is offset by kind ([`offset_surfaces`], row `OF2`): a
//!    collapse of a surface is that face's refusal.
//! 2. **Edge meets.** Every edge of an asked face gets the closed-form intersection of its
//!    two faces' new surfaces (`scx_ssi::analytic`'s built pairs), and every vertex of such an
//!    edge the meet of its edges' curves with its faces' surfaces. Unasked neighbours keep
//!    their surfaces and are extended to the moved faces: `scx_local::replace_faces` (78
//!    `LO3`) does exactly this with the topology kept, so it is called, not repeated. A
//!    NURBS face goes on the certified net of its offset, and a pair with no closed form is
//!    traced by the general intersection held to the approximation tolerance (row `OF3n`,
//!    [`crate::meets`]); an uncertified net is [`OffsetUnsupported::Net`].
//! 3. **Reach.** Where the meets cannot follow the old edges (an edge's ends meet or cross,
//!    a pair never meets), the offset changes the topology. A convex body of planes then has
//!    an exact answer: its offset is the intersection of its faces' moved half-spaces, and
//!    one small linear programme decides whether that holds a solid
//!    ([`OffsetError::Collapses`] with the overshoot when it does not). The programme is
//!    charged to the budget, one unit per constraint read; there is no cap.
//! 4. **Gate.** The result's plane faces' loops are read as regions (no crossing), and the
//!    body is checked for faces passing through each other (`scx_check`, `CF3`). A crossing is
//!    [`OffsetUnsupported::TopologyChanges`]: never a self-crossing body.
//!
//! 5. **Topology changes** (row `OF3b`, [`Join::Extend`]). Where the replacement refuses a
//!    change of topology or the gate finds a crossing, a body of planes is offset again by
//!    winding number (`planar`): the raw offset's faces, with step faces where coplanar sides
//!    part, are resolved to where they wind at least once, and the result is gated as in
//!    step 4. A body of planes that is not convex and winds round nothing is
//!    [`OffsetError::NoSolid`].
//!
//! **Round** (row `OF4`). [`Join::Round`] is the extended offset with each edge where the
//! offsets part (convex outward, concave inward) rounded by a ball of the distance, whose
//! centre runs along the old edge: the edge tube, and a vertex ball where three tubes meet.
//! The rounding is `scx_blend`'s rolling ball on the extended offset (steps 1-3, ungated and
//! not resolved by step 5, since the tubes are named by the old edges), then the same gate.
//! A change of topology under [`Join::Round`] stays [`OffsetUnsupported::TopologyChanges`].
//!
//! **Revolutions** (research 74 §104, `CO22`). A closed group of asked faces of revolution
//! about one axis at one distance, smooth across its edges (a spheroid, a NURBS ball, a
//! cavity), is offset whole before the join, each face on the revolution of its offset
//! meridian, under either join; the rest of the asks are joined on the result.
//!
//! **Not built**: topology changes on curved faces (the pin's curved step gaps; a shell
//! reads some as a union of terms, the pin's cut ball among them, `terms`) and under
//! [`Join::Round`]; tangent meets; other procedural faces
//! ([`OffsetUnsupported::Kind`]); a vertex where a traced edge meets a third NURBS face
//! (`OF3n`, undecided). Each is typed, and there is no pipe.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Report, record_owed};
use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId};
use scx_check::{Finding, Undecided};
use scx_curve::Curve;
use scx_local::{
    LocalCause, LocalError, LocalRefusal, Offsetting, ReplaceRefusal, ReplaceUnsupported,
    touching_loops_hold,
};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{LoopId, Region, Segment, SegmentRef, touching_pairs};
use scx_ssi::SsiError;
use scx_surface::Surface;

use crate::error::{
    OffsetError, OffsetFacesError, OffsetSurfaceError, OffsetUnsupported, WallContact,
};
use crate::faces::offsets_by;
use crate::margin::{extension_margins, outward_sign};
use crate::meets::{Meet, continued_ruled, meet_revolved, meet_surface};
use crate::moved_round;
use crate::planar::{Planar, planar_offset};
use crate::reach::{Reach, convex_reach};

/// How the offsets of two faces across an edge are joined.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Join {
    /// Each face's offset is extended until it meets its neighbour's.
    Extend,
    /// The offset faces (the slabs' outer sides), with an edge tube where two offsets part
    /// and a vertex ball where tubes meet (research 80 §6f, row `OF4`):
    /// outward the body grown by a ball, inward the body eroded by one.
    Round,
}

/// The result kind of [`offset_faces`]: nothing is skipped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Offset {}

/// `body` with each face of `asks` offset by its distance away from the material (positive
/// grows a solid there), joined by `join` (module docs).
///
/// The work in the report is the replacement's intersections plus the reach's units.
///
/// # Errors
///
/// - [`OffsetError::NoFaces`], [`OffsetError::OtherDocument`];
/// - [`OffsetError::Faces`] for a face not in the body, asked twice, with solid on both
///   sides, or whose surface collapses;
/// - [`OffsetError::Collapses`] when the offset leaves no solid, [`OffsetError::NoSolid`]
///   when it leaves none of a body that is not convex;
/// - [`OffsetError::Unsupported`]: a tangent or non-closed-form meet, a face of another
///   kind, a change of topology; for [`Join::Round`], unequal distances or an undecided
///   convexity across an edge to round;
/// - [`OffsetError::Round`]: [`Join::Round`]'s tubes and balls refused by the blend;
/// - [`OffsetError::Exhausted`], [`OffsetError::Stopped`];
/// - [`OffsetError::Local`] for the replacement's other refusals and defects.
pub fn offset_faces(
    body: &Brep,
    asks: &[(FaceId, Length)],
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let mark = cx.scratch.owed_mark();
    // A solid with cavities asked whole at one distance is offset shell by shell (PF1901,
    // `crate::by_shell`); any other body face by face.
    let made = match crate::by_shell::offset_faces_by_shell(body, asks, join, cx) {
        // A change of topology the join cannot follow is named, where the pin names it, by the
        // face the move closes or the side a plane passes (row `PT16`, `crate::closes`).
        Err(
            e @ (OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })
            | OffsetError::WallsTouch { .. }
            | OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(
                ReplaceRefusal::ConePastApex { .. },
            )))),
        ) => {
            let found = match &e {
                OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces }) => {
                    faces.as_slice()
                }
                _ => &[],
            };
            Err(crate::closes::named(body, asks, found, cx).unwrap_or(e))
        }
        made => made,
    };
    made.map(|mut done| {
        if let Some(warnings) = record_owed(&mut done.body, cx.scratch, mark) {
            done.report.warnings.extend(warnings);
            done.report.warnings.sort();
            done.report.warnings.dedup();
        }
        done
    })
}

/// [`offset_faces`] with the join's own refusals as they stand, for a caller that offsets
/// some faces of a body and keeps the rest (the pin's local operation, [`Offsetting::Faces`]).
pub(crate) fn offset_faces_by(
    body: &Brep,
    asks: &[(FaceId, Length)],
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    offset_faces_as(body, asks, Offsetting::Faces, join, cx).map(|g| g.done)
}

/// [`offset_faces_by`] for a body offset whole (the pin's shell or solid offset,
/// [`Offsetting::Body`]): the shell's and the thin wall's routes, which read a change of
/// topology to take their fallbacks.
pub(crate) fn offset_body_by(
    body: &Brep,
    asks: &[(FaceId, Length)],
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    offset_faces_opened(body, asks, &BTreeSet::new(), join, cx).map(|g| g.done)
}

/// [`offset_body_by`] for a shell's cavity: `open` are the shell's open faces, the faces not
/// asked that the cavity opens through (the pin's shell faces). A wall tangent to a flat one
/// is stepped to it, never extended across (`scx_local::replace_faces_opened`). With the
/// offset, the body its route's gate passed whole where it has one ([`Gated`]).
pub(crate) fn offset_faces_opened(
    body: &Brep,
    asks: &[(FaceId, Length)],
    open: &BTreeSet<FaceId>,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    offset_faces_as(body, asks, Offsetting::Body { open }, join, cx)
}

/// An offset, with the body its route's gate passed whole where the route ends on one (row
/// `PF2337`): a body every pair of whose faces the gate asked whether they cross, or that
/// its construction decided (`gated_pairs`). A shell reads it to leave unasked the pairs of
/// its cavity's faces copied from that body unchanged.
pub(crate) struct Gated {
    /// The offset.
    pub(crate) done: Done<Offset>,
    /// The body the gate passed; `None` where the route's last step is not one (a feature put
    /// back on, holes drilled again, a meridian section, a blend made again, a rebuild by
    /// winding number, the rounded join).
    pub(crate) passed: Option<Passed>,
}

/// Which body a [`Gated`] offset's gate passed.
pub(crate) enum Passed {
    /// The offset's body as it stands.
    Result,
    /// This body, of the same ids, before a last step that keeps every id but may change
    /// surfaces (`read_nets::back`): a face of the result is the gated one only where the two
    /// are the same by identity.
    Before(Brep),
}

impl Gated {
    /// An offset whose body is the one its gate passed.
    const fn passed(done: Done<Offset>) -> Self {
        Self {
            done,
            passed: Some(Passed::Result),
        }
    }

    /// An offset whose route ends on no gated body.
    const fn unpassed(done: Done<Offset>) -> Self {
        Self { done, passed: None }
    }

    /// The offset with its changes and work merged into an earlier step's by `merge`, which
    /// keeps the body as it is (a route that carried or cut a piece first).
    fn after(self, merge: impl FnOnce(Done<Offset>) -> Done<Offset>) -> Self {
        Self {
            done: merge(self.done),
            passed: self.passed,
        }
    }
}

/// The offset of `asks` as `offsetting` stands for ([`offset_faces_by`],
/// [`offset_faces_opened`]).
fn offset_faces_as(
    body: &Brep,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(OffsetError::OtherDocument);
    }
    if asks.is_empty() {
        return Err(OffsetError::NoFaces);
    }
    // Procedural faces asked or beside an asked face are offset on their nets (PF1050,
    // `crate::read_nets`), as the pin's B-spline bases are.
    if let Some(read) = crate::read_nets::read(body, asks, cx)? {
        let done = offset_faces_as(&read.body, asks, offsetting, join, cx)?;
        return crate::read_nets::back(read, asks, done, cx);
    }
    // Closed groups of revolutions are offset whole first (research 74 §104, `CO22`); the
    // join takes the rest on the carried body, whose face ids stand.
    let made = match crate::revolved::carry(body, asks, cx) {
        Err(e) => Err(e),
        // A smooth body of closed-form faces asked whole at one distance keeps its topology
        // (row `PT16`, `crate::smooth`): read only where the face-by-face join refuses it.
        Ok(None) => match joined(body, asks, offsetting, join, cx) {
            // scx's own retry (RD54, PF1221): what the carry builds owes `Owed::ScxRetry`.
            // Removal: decide the carry up front from the body's faces and the distances.
            Err(e) if !matches!(e, OffsetError::Stopped) => {
                match crate::smooth::carry(body, asks, cx)? {
                    Some(c) => gate(&c.body, cx).map(|()| {
                        cx.scratch.owe(Owed::ScxRetry, None);
                        Gated::passed(Done::new(c.body, c.changes, Report::empty(c.work)))
                    }),
                    None => Err(e),
                }
            }
            made => made,
        },
        Ok(Some(c)) if c.rest.is_empty() => gate(&c.body, cx)
            .map(|()| Gated::passed(Done::new(c.body, c.changes, Report::empty(c.work)))),
        Ok(Some(c)) => joined(&c.body, &c.rest, offsetting, join, cx).map(|g| {
            g.after(|done| {
                let work = c.work.saturating_add(done.report.work);
                let changes = c.changes.then(done.changes, &done.body, |o| o);
                Done::new(done.body, changes, Report::empty(work))
            })
        }),
    };
    match made {
        // A ball offset inward by its radius or more leaves no solid (research 80 `OF10`).
        Err(e) if ball_reach(body, asks, &e).is_some() => Err(OffsetError::Collapses {
            short: ball_reach(body, asks, &e).unwrap_or(0.0),
        }),
        // A face that collapses, a cone's apex the round join would ball, a change of
        // topology, a seam or a meet the face-by-face join cannot follow: a solid of
        // revolution offset whole is read in its meridian plane, where the offset is exact
        // by construction (research 74 §97 and §99, `CO18`, `CO19`, `CO20`); any other
        // body keeps the refusal.
        // scx's own retry (RD54, PF1221): what the section builds owes `Owed::ScxRetry`.
        // Removal: read a solid of revolution offset whole in its section up front.
        Err(e) if sectioned(&e) => match crate::regions::by_section(body, asks, join, cx)? {
            Some(done) => {
                cx.scratch.owe(Owed::ScxRetry, None);
                Ok(Gated::unpassed(done))
            }
            None => Err(e),
        },
        made => made,
    }
}

/// The faces of `asks` offset one by one and joined by `join`.
fn joined(
    body: &Brep,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    let extend = |body: &Brep, cx: &mut Cx<'_>| match crate::blends::with_blends(
        body, asks, offsetting, cx,
    )? {
        Some(done) => Ok(Gated::unpassed(done)),
        None => extend_resolved_gated(body, asks, &[], offsetting, cx),
    };
    // A branch that the inward offset erodes away whole is taken off first, and the rest
    // offset (the pin's `extinct_branches`, `crate::extinct`).
    if join == Join::Extend
        && let Some(cut) = crate::extinct::without_branches(body, asks, cx)?
    {
        let rest: Vec<(FaceId, Length)> = asks
            .iter()
            .copied()
            .filter(|&(f, _)| cut.body.face(f).is_some())
            .collect();
        return Ok(
            joined(&cut.body, &rest, offsetting, join, cx)?.after(|done| {
                let work = cut.report.work.saturating_add(done.report.work);
                let changes = cut.changes.then(done.changes, &done.body, |o| o);
                Done::new(done.body, changes, Report::empty(work))
            }),
        );
    }
    // A lens whose offset is empty is deleted, its neighbours meeting across it, and the
    // rest offset; the offset must keep inside the lens's moved plane (the pin's
    // `empty_lens`, `crate::lens`).
    if join == Join::Extend
        && let Some(lens) = crate::lens::empty(body, asks, cx)?
    {
        let rest: Vec<(FaceId, Length)> = asks
            .iter()
            .copied()
            .filter(|&(f, _)| lens.cut.body.face(f).is_some())
            .collect();
        let made = joined(&lens.cut.body, &rest, offsetting, join, cx)?;
        lens.inside(body, &made.done.body, cx)?;
        return Ok(made.after(|done| {
            let work = lens.cut.report.work.saturating_add(done.report.work);
            let changes = lens.cut.changes.then(done.changes, &done.body, |o| o);
            Done::new(done.body, changes, Report::empty(work))
        }));
    }
    match join {
        // A feature standing on a moved plane over a round on it comes off, the plane moves
        // with its round following, and the feature goes back on, its underside moved with
        // the plane (the pin's #22810, `crate::standing`).
        Join::Extend => match crate::standing::over_moved_round(body, asks, cx)? {
            Some((round, on, d)) => {
                let refuse = || crate::standing::refused(round);
                let extend = |b: &Brep, cx: &mut Cx<'_>| extend(b, cx).map(|g| g.done);
                crate::standing::without(body, &on.ok_or_else(refuse)?, d, cx, extend)?
                    .map(Gated::unpassed)
                    .ok_or_else(refuse)
            }
            // A move that refuses with a plain hole opening on a moved plane is made again
            // with the holes filled first and drilled again after; that failing too, the
            // first refusal stands (the pin's #24675 retry, `crate::holes`, Owed::PinRetry).
            None => match extend(body, cx) {
                Err(first) => crate::holes::without_holes(body, asks, offsetting, first, cx)
                    .map(Gated::unpassed),
                made => made,
            },
        },
        Join::Round => crate::round::round(body, asks, cx).map(Gated::unpassed),
    }
}

/// How far past its radius a ball is offset inward, when `refused` is a face's radius
/// collapsing and the body is a ball: every face on one sphere (the same centre and radius
/// within the intersection tolerance), solid on one side (so inside: the outside reaches infinity), and
/// every face asked at the same distance `d <= -r`. The regularized offset is then empty
/// (research 80 `OF10`): at `d = -r` the erosion is the centre alone, a set of no volume, so
/// `short` is zero, as for a block whose walls just meet; beyond it, `|d| - r`.
fn ball_reach(body: &Brep, asks: &[(FaceId, Length)], refused: &OffsetError) -> Option<f64> {
    let OffsetError::Faces(OffsetFacesError::Face {
        cause:
            OffsetSurfaceError::Collapses {
                part: crate::error::Part::Radius,
                ..
            },
        ..
    }) = refused
    else {
        return None;
    };
    let tol = body.resolution().xsect().mm();
    let d = asks.first()?.1.mm();
    if asks.len() != body.faces().len() || asks.iter().any(|&(_, a)| a.mm() != d) {
        return None;
    }
    let mut ball: Option<(Point3, f64)> = None;
    for face in body.faces() {
        let Surface::Sphere(s) = face.surface() else {
            return None;
        };
        if !asks.iter().any(|&(f, _)| f == face.id()) {
            return None;
        }
        let solid = |side| face.shell(side).region().is_solid();
        if solid(scx_brep::FaceSide::Front) == solid(scx_brep::FaceSide::Back) {
            return None;
        }
        let (c, r) = (s.frame().origin(), s.radius().mm());
        match ball {
            None => ball = Some((c, r)),
            Some((c0, r0)) if c.distance(c0) <= tol && (r - r0).abs() <= tol => {}
            Some(_) => return None,
        }
    }
    let (_, r) = ball?;
    (-d >= r - tol).then(|| (-d - r).max(0.0))
}

/// Whether the face-by-face refusal is one the meridian section may settle: any refusal
/// of the offset's own making, not the input's (a face not asked rightly, another
/// document), a stop, the budget or a defect, which the section would only hide.
const fn sectioned(e: &OffsetError) -> bool {
    match e {
        OffsetError::Faces(OffsetFacesError::Face { cause, .. }) => {
            !matches!(cause, OffsetSurfaceError::Stopped)
        }
        OffsetError::Collapses { .. }
        | OffsetError::NoSolid
        | OffsetError::Unsupported(_)
        | OffsetError::WallsTouch { .. }
        | OffsetError::Round(_) => true,
        OffsetError::Local(l) => matches!(l, LocalError::Refused(_) | LocalError::Unsupported(_)),
        _ => false,
    }
}

/// [`Join::Extend`] on faces that touch no blend: the extended join, gated, with a refusal or
/// a crossing that a change of topology may cause offset again by winding number (module
/// docs, step 5). `rounds` are the asked faces that are rounds moved in place
/// ([`crate::moved_round`]), the only procedural faces let in. The work is the
/// replacement's plus the budget's, or the budget's alone when step 5 builds the body.
pub(crate) fn extend_resolved(
    body: &Brep,
    asks: &[(FaceId, Length)],
    rounds: &[FaceId],
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    extend_resolved_gated(body, asks, rounds, offsetting, cx).map(|g| g.done)
}

/// [`extend_resolved`], with the body its gate passed where the result is one ([`Gated`]).
fn extend_resolved_gated(
    body: &Brep,
    asks: &[(FaceId, Length)],
    rounds: &[FaceId],
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    kinds(body, asks, rounds)?;
    // A face beside a moved plane that closes on the way is taken out first, and the move made
    // on the body without it (row `PF875`, `crate::passes`).
    // Where every moved plane lands on a face that stays, the move is made there, the faces
    // joined (`crate::passes::landing`).
    match crate::passes::squeezed(body, asks, cx)? {
        Some(crate::passes::Squeezed::Landed(done)) => {
            gate(&done.body, cx)?;
            Ok(Gated::passed(done))
        }
        Some(crate::passes::Squeezed::Closed(pre)) => {
            // The planes that landed are gone; the rest move on.
            let rest: Vec<(FaceId, Length)> = asks
                .iter()
                .copied()
                .filter(|&(f, _)| pre.body.face(f).is_some())
                .collect();
            Ok(banded(&pre.body, &rest, offsetting, cx)?.after(|done| {
                let work = pre.report.work.saturating_add(done.report.work);
                let changes = pre.changes.then(done.changes, &done.body, |o| o);
                Done::new(done.body, changes, Report::empty(work))
            }))
        }
        None => banded(body, asks, offsetting, cx),
    }
}

/// [`gated`], where faces are offset and the rest kept, on the body less a band the move
/// closes on the way, which does not move itself (the pin's eliminated band, #25602,
/// [`crate::closes::without_band`]).
fn banded(
    body: &Brep,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    if !matches!(offsetting, Offsetting::Faces) {
        return gated(body, asks, offsetting, cx);
    }
    let Some(cut) = crate::closes::without_band(body, asks, cx)? else {
        return gated(body, asks, offsetting, cx);
    };
    Ok(gated(&cut.body, asks, offsetting, cx)?.after(|done| {
        let work = cut.report.work.saturating_add(done.report.work);
        let changes = cut.changes.then(done.changes, &done.body, |o| o);
        Done::new(done.body, changes, Report::empty(work))
    }))
}

/// [`extend_resolved`]'s join on `body` as it stands: extended, gated, and resolved by winding
/// number where refused.
fn gated(
    body: &Brep,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    let mut budget = cx.budget();
    let done = match extended(body, asks, offsetting, &mut budget, cx) {
        Ok(done) => done,
        Err(refused) => return resolve(body, asks, refused, &mut budget, cx).map(Gated::unpassed),
    };
    if let Err(e) = gate(&done.body, cx) {
        return resolve(body, asks, e, &mut budget, cx).map(Gated::unpassed);
    }
    Ok(Gated::passed(done))
}

/// The faces of `asks` offset and joined by [`Join::Extend`], not yet gated and never
/// resolved by winding number (the topology is kept or refused): the work in the report is
/// the replacement's plus the budget's. The rounded join's base (research 80 §6f), which
/// the pin has no operation for: read as faces offset ([`Offsetting::Faces`]).
pub(crate) fn extend(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    kinds(body, asks, &[])?;
    let mut budget = cx.budget();
    extended(body, asks, Offsetting::Faces, &mut budget, cx)
}

/// Steps 1-3 on a budget the caller keeps (so step 5 charges the same one).
fn extended(
    body: &Brep,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    budget: &mut scx_num::budget::Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    // Analytic faces read no aim and no budget (OF2's closed forms); a NURBS face's offset
    // stands on its certified net, fitted within the approximation tolerance (OF3n). An edge
    // is fitted out to its extension margin (PT80), the one growth.
    let aim = body.resolution().approx().mm();
    let done = replaced_on_nets(body, asks, offsetting, aim, budget, cx)?
        .map_err(|e| replaced(body, asks, e, budget))?;
    // A plane face whose loops now cross (an inner loop's wall moved past the outer loop's)
    // is rebuilt from the stretches that bound it, as the pin's `resolve_crossing_loops`
    // rebuilds its offset faces before the merge (`scx_local::resolve_crossing_loops`).
    let planes: BTreeSet<FaceId> = done
        .body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)) && f.loops().len() > 1)
        .map(Face::id)
        .collect();
    let moved: BTreeSet<FaceId> = asks.iter().map(|&(f, _)| f).collect();
    let done: Done<scx_local::Replaced> =
        match scx_local::resolve_crossing_loops(&done.body, &planes, &moved, cx)
            .map_err(|e| replaced(body, asks, e, budget))?
        {
            Some(r) => {
                let changes = done.changes.then(r.changes, &r.body, |o| o);
                let work = done.report.work.saturating_add(r.report.work);
                Done::new(r.body, changes, Report::empty(work))
            }
            None => Done::new(done.body, done.changes, Report::empty(done.report.work)),
        };
    Ok(Done::new(
        done.body,
        done.changes,
        Report::empty(done.report.work.saturating_add(budget.used())),
    ))
}

/// The replacement with every asked face on its offset's surface, NURBS faces on nets grown
/// by their extension margins ([`meet_surface`]).
fn replaced_on_nets(
    body: &Brep,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    aim: f64,
    budget: &mut scx_num::budget::Budget,
    cx: &mut Cx<'_>,
) -> Result<Result<Done<scx_local::Replaced>, LocalError>, OffsetError> {
    let stop = cx.stop;
    let distances: BTreeMap<FaceId, f64> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
    let zone = body.resolution().zone().mm();
    let proofs = cx.settings.proofs;
    // Revolutions first: offset on their own domain, their base is not continued (`meets`
    // module docs, "A revolution").
    let mut revolved = offsets_by(body, asks, stop, |face, along| {
        meet_revolved(face, along, &distances, (aim, proofs), zone, budget, stop)
    })
    .map_err(OffsetError::Faces)?
    .into_iter()
    .filter_map(|(face, _, _, meet)| Some((face, meet?)))
    .collect::<BTreeMap<FaceId, Meet>>();
    let ruled = continued_ruled(body, asks, &revolved, &distances, zone, budget, stop)
        .map_err(OffsetError::Faces)?;
    let made = offsets_by(body, asks, stop, |face, along| {
        match revolved.remove(&face.id()) {
            Some(meet) => Ok(meet),
            None => meet_surface(
                face,
                along,
                &distances,
                (aim, proofs),
                (zone, ruled),
                budget,
                stop,
            ),
        }
    })
    .map_err(OffsetError::Faces)?;
    let mut with: Vec<(FaceId, Surface)> = Vec::with_capacity(made.len());
    let mut alongs: BTreeMap<FaceId, f64> = BTreeMap::new();
    let mut nets = false;
    let mut rounds: Vec<FaceId> = Vec::new();
    let mut rails: BTreeMap<EdgeId, Curve> = BTreeMap::new();
    let mut exacts: BTreeMap<FaceId, Surface> = BTreeMap::new();
    let mut fits: BTreeMap<FaceId, Accuracy> = BTreeMap::new();
    for (face, _, along, meet) in made {
        // A stand-in's distance from the exact offset: a net's, a revolution's when proved (row PF2849).
        if let Some(acc) = meet.fit() {
            fits.insert(face, acc);
        }
        match meet {
            Meet::Exact(s) => {
                nets |= matches!(s, Surface::Nurbs(_));
                with.push((face, s));
            }
            // A revolution's offset whose meridian fit was deferred (row PF2826): `fits` holds
            // the fit's estimate only for the replacement and writes it on no record of the
            // body, so the face carries the note (settled by `offset_faces`, on its first edge
            // that owes no proof).
            Meet::Revolved { net, deferred, .. } => {
                nets |= matches!(net, Surface::Nurbs(_));
                with.push((face, net));
                if deferred {
                    let _ = cx.defer_at(Owed::FitWithin, Some(scx_brep::Entity::Face(face)));
                }
            }
            Meet::Net {
                net,
                exact,
                deferred,
                owed,
                ..
            } => {
                nets = true;
                for o in owed {
                    cx.scratch.owe(o, Some(scx_brep::Entity::Face(face)));
                }
                // A net fitted under `Proofs::Defer` (row PF2827): its bound is an estimate,
                // kept out of `fits` (row PF2873), and the net is the face, so no record of
                // the body carries its distance from the exact offset. The face carries the
                // note (row PF2852), settled where `op::deferred` lists it.
                if deferred {
                    let _ = cx.defer_at(Owed::OffsetFit, Some(scx_brep::Entity::Face(face)));
                }
                with.push((face, net));
                exacts.insert(face, exact);
            }
            Meet::Round(round) => {
                nets = true;
                with.push((face, round.net));
                rails.extend(round.rails);
                rounds.push(face);
            }
            Meet::No(why) => {
                return Err(OffsetError::Unsupported(OffsetUnsupported::Net {
                    face,
                    why,
                }));
            }
        }
        alongs.insert(face, along.mm());
    }
    // An edge between two faces tangent along it and moved alike is moved along their shared
    // normal, not met: their nets touch there and have no transverse section (row `PF81`).
    // So is one whose other face holds it moved (row `PF773`, [`crate::smooth::moved_edges`]).
    // A net's edges are read, and closed-form ones only between two faces whose offsets are
    // one surface (row `PF1431`, coplanar walls of a swept or extruded body).
    // A smooth vertex every face there moves away from alike goes to its image (row `PF6`).
    // So does an end of a near-tangent carried edge, to its moved end (row `PF2212`).
    let mut images = crate::smooth::vertex_images(body, &alongs);
    let new: BTreeMap<FaceId, &Surface> = with.iter().map(|(f, s)| (*f, s)).collect();
    let (mut given, mut records) = crate::smooth::moved_edges(body, &alongs, &new, budget, stop);
    crate::smooth::carried_end_images(body, (&given, &records), &new, &mut images, budget, stop);
    // A chord a lens collapse left off its curved face moves with its plane (row `PF2667`).
    crate::coincident::off_chords(
        body,
        &alongs,
        &new,
        (&mut given, &mut records),
        budget,
        stop,
    );
    if !nets {
        return Ok(scx_local::replace_faces_opened(
            body,
            &with,
            (given, records),
            fits,
            images,
            offsetting,
            cx,
        ));
    }
    // the rails' records are measured once the body is made (`moved_round::recorded`)
    let rail_edges: BTreeSet<EdgeId> = rails.keys().copied().collect();
    given.extend(rails);
    // A crease between two faces on nets that turns tangent at an end is met on their exact
    // offsets, station by station, decided up front (row `PF1511`): near that end their nets
    // touch at a vanishing angle, and their section is known only to the nets' gap over it.
    // A crease between a face on a net and one whose offset is a closed form (a cone chamfer
    // beside a blend chamfer's net, #24797) is met the same way: the closed form is its own
    // exact offset.
    let closed: BTreeMap<FaceId, &Surface> = with
        .iter()
        .filter(|(f, s)| !exacts.contains_key(f) && is_closed_form(s))
        .map(|(f, s)| (*f, s))
        .collect();
    let margins: BTreeMap<FaceId, f64> = exacts
        .keys()
        .chain(closed.keys())
        .filter_map(|&f| {
            let face = body.face(f)?;
            Some((f, crate::margin::extension_margin(face, &distances)?))
        })
        .collect();
    let creases = crate::stations::creases(
        body,
        &alongs,
        (&exacts, &closed),
        (&margins, &images),
        &given,
        aim,
        budget,
        stop,
    )?;
    // the creases met at stations owe their proof; a near-tangent carry's record is proved
    let owed: Vec<EdgeId> = creases.keys().copied().collect();
    for (e, s) in creases {
        given.insert(e, s.curve);
        records.insert(e, s.record);
    }
    let mut made = scx_local::replace_faces_opened(
        body,
        &with,
        (given, records),
        fits,
        images,
        offsetting,
        cx,
    );
    if let Ok(done) = &mut made {
        if !rounds.is_empty() {
            done.body = moved_round::recorded(&done.body, &rounds, &rail_edges, aim, cx)?;
        }
        // the creases met at stations keep their ids, written with their records
        for e in owed {
            if done.body.edge(e).is_some() {
                cx.scratch
                    .owe(Owed::CreaseStations, Some(scx_brep::Entity::Edge(e)));
            }
        }
    }
    Ok(made)
}

/// A refusal that a change of topology may cause, offset again by winding number when the
/// body is all planes (module docs, step 5); any other refusal stands.
fn resolve(
    body: &Brep,
    asks: &[(FaceId, Length)],
    refused: OffsetError,
    budget: &mut scx_num::budget::Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let changes = OffsetError::changes_topology;
    let resolvable = changes(&refused) || matches!(refused, OffsetError::Local(_));
    if !resolvable {
        return Err(refused);
    }
    match planar_offset(body, asks, budget, cx) {
        Ok(None) => Err(refused),
        Ok(Some(Planar::Empty)) => Err(match convex_reach(body, asks, budget) {
            Ok(Some(Reach::Empty { short })) => OffsetError::Collapses { short },
            Ok(_) => OffsetError::NoSolid,
            Err(_) => OffsetError::Exhausted,
        }),
        Ok(Some(Planar::Solid(built))) => {
            let (brep, changes) = *built;
            gate(&brep, cx)?;
            Ok(Done::new(brep, changes, Report::empty(budget.used())))
        }
        // The winding path's own refusal hides no more telling cause.
        Err(e) if changes(&e) && !changes(&refused) => Err(refused),
        Err(e) => Err(e),
    }
}

/// No asked face and no neighbour across its edges is procedural but `rounds`: the general surface
/// intersection reads no procedural surface yet (`OF3n` as built).
fn kinds(body: &Brep, asks: &[(FaceId, Length)], rounds: &[FaceId]) -> Result<(), OffsetError> {
    for &(id, _) in asks {
        // A face not in the body is the face step's refusal.
        let Some(face) = body.face(id) else { continue };
        let mut near: BTreeSet<FaceId> = BTreeSet::from([id]);
        for u in face.uses() {
            near.extend(u.edge().fins().map(|f| f.face));
        }
        for f in near {
            if !rounds.contains(&f)
                && body
                    .face(f)
                    .is_some_and(|n| matches!(n.surface(), Surface::Procedural(_)))
            {
                return Err(OffsetError::Unsupported(OffsetUnsupported::Kind {
                    face: f,
                }));
            }
        }
    }
    Ok(())
}

/// The replacement's refusal as the offset's: a change of topology is first asked of the
/// reach.
fn replaced(
    body: &Brep,
    asks: &[(FaceId, Length)],
    e: LocalError,
    budget: &mut scx_num::budget::Budget,
) -> OffsetError {
    let unsupported = |u| OffsetError::Unsupported(u);
    match e {
        LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::GapDoesNotClose { faces })) => {
            match convex_reach(body, asks, budget) {
                Ok(Some(Reach::Empty { short })) => OffsetError::Collapses { short },
                Ok(_) => unsupported(OffsetUnsupported::TopologyChanges { faces }),
                Err(_) => OffsetError::Exhausted,
            }
        }
        // A face's loop crossing itself on its new surface: the face parts there, a change of
        // topology (the pin's `crossing_loops` split, #25013), which a shell builds from its
        // regions (`crate::shell`).
        LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::LoopCrossesItself { face })) => {
            unsupported(OffsetUnsupported::TopologyChanges { faces: vec![face] })
        }
        LocalError::Unsupported(LocalCause::Replace(u)) => match u {
            ReplaceUnsupported::Procedural { face } => {
                unsupported(OffsetUnsupported::Kind { face })
            }
            // An edge's section that stalled or stayed unresolved, where its faces are proved
            // tangent at an end lying on a face not offset (row PF2409's slot loft, PF2941).
            ReplaceUnsupported::Section {
                edge,
                cause: cause @ (SsiError::Stalled { .. } | SsiError::Unresolved { .. }),
            } => match cause
                .at()
                .and_then(|failed| tangent_end_outside(body, asks, edge, failed))
            {
                Some(at) => OffsetError::TangentEndOutside { edge, at, cause },
                None => OffsetError::Local(LocalError::Unsupported(LocalCause::Replace(
                    ReplaceUnsupported::Section { edge, cause },
                ))),
            },
            other => OffsetError::Local(LocalError::Unsupported(LocalCause::Replace(other))),
        },
        LocalError::Stopped => OffsetError::Stopped,
        other => OffsetError::Local(other),
    }
}

/// Where edge `edge`'s two faces, both offset the same distance `d`, are proved tangent at an
/// end of it that lies on a plane face not offset (an open face of a shell, or one kept), with
/// a side of each face parted ([`Margins::parted`](crate::margin::Margins)), and the section
/// failed at `failed`, past that plane (off the material's side by more than the zone): that
/// end's point.
///
/// There the two offsets meet tangentially at the end's offset, which lies off both faces,
/// in their continuations past the face not offset: their section has a tangent contact
/// there, and the failure is in that continuation ([`OffsetError::TangentEndOutside`]). A
/// failure on the face side of the plane is another one, passed on as it is. Tangent is
/// [`scx_bodyq::convex_at`]'s proof that the faces' normals agree within `zone / |d|`, the
/// angle at which their offsets `d` away part by no more than the zone. Read only after the
/// section failed; `None` where any of it is not proved.
fn tangent_end_outside(
    body: &Brep,
    asks: &[(FaceId, Length)],
    edge: EdgeId,
    failed: Point3,
) -> Option<Point3> {
    let distances: BTreeMap<FaceId, f64> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
    let e = body.edge(edge)?;
    let faces: Vec<Face<'_>> = e.uses().map(scx_brep::Use::face).collect();
    let [fa, fb] = faces.as_slice() else {
        return None;
    };
    let (da, db) = (distances.get(&fa.id())?, distances.get(&fb.id())?);
    #[allow(clippy::float_cmp)] // the same asked offset, not a computed value
    if da != db || *da == 0.0 {
        return None;
    }
    let zone = body.resolution().zone().mm();
    let smooth = zone / da.abs();
    if !(smooth > 0.0 && smooth < core::f64::consts::FRAC_PI_2) {
        return None;
    }
    let parted = |f: &Face<'_>| {
        extension_margins(*f, &distances, zone).is_some_and(|m| m.parted.iter().any(|&p| p))
    };
    if !(parted(fa) && parted(fb)) {
        return None;
    }
    let (fa, fb) = (fa.id(), fb.id());
    [e.start(), e.end()].into_iter().find_map(|v| {
        // A plane face at the end other than the edge's own, not offset, with the failure
        // past it.
        let open = v.edges().any(|o| {
            o.uses().any(|u| {
                let f = u.face();
                let Surface::Plane(p) = f.surface() else {
                    return false;
                };
                let out = p.normal(Point2::new(0.0, 0.0)).as_vec() * outward_sign(f);
                f.id() != fa
                    && f.id() != fb
                    && distances.get(&f.id()).is_none_or(|&d| d == 0.0)
                    && (failed - p.frame().origin()).dot(out) > zone
            })
        });
        let tangent = matches!(
            scx_bodyq::convex_at(body, edge, v.id(), smooth),
            Ok(scx_bodyq::Convexity::Tangent)
        );
        (open && tangent).then(|| v.point())
    })
}

/// The result's plane faces have loops that do not cross, and no two faces of the body pass
/// through each other.
pub(crate) fn gate(body: &Brep, cx: &mut Cx<'_>) -> Result<(), OffsetError> {
    gated_pairs(body, Asked::All, cx)
}

/// [`gate`] on a body whose faces `kept` are carried over unchanged (surface and loops) from
/// an input already known to have no two faces passing through each other: every face's loops
/// are read, but a pair of two kept faces is not asked whether it crosses, since neither
/// changed (row `PF1445`: a shell's outer faces are its input's). Nor is a pair of two faces
/// of `copied`, each the same by identity as a face of another body that passed [`gate`]
/// whole (row `PF2337`: a shell's cavity faces copied from its gated offset, `shell::unchanged`).
/// `copied` is asked for only once every face's loops hold, so a body the loops refuse pays
/// nothing for it. Chosen from the topology and identities before any pair is asked.
pub(crate) fn gate_new(
    body: &Brep,
    kept: &BTreeSet<FaceId>,
    copied: impl FnOnce() -> BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    loops_hold(body)?;
    let copied = copied();
    pairs_asked(body, Asked::New(kept, &copied), cx)
}

/// [`gate`] on a body some of whose pairs of faces its maker decided by construction before
/// building it (a thickened sheet's layers of one swept surface, the offsets meeting at a
/// tangent-ended crease, row `PF1465`): every face's loops are read, but a pair in `decided`
/// is not asked. Chosen before anything is asked.
pub(crate) fn gate_except(
    body: &Brep,
    decided: &BTreeSet<(FaceId, FaceId)>,
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    gated_pairs(body, Asked::Except(decided), cx)
}

/// Which pairs of faces [`gated_pairs`] asks.
#[derive(Clone, Copy)]
enum Asked<'a> {
    /// Every pair whose boxes meet.
    All,
    /// Those not of two faces carried over unchanged from the input, nor of two copied
    /// unchanged from a gated body ([`gate_new`]).
    New(&'a BTreeSet<FaceId>, &'a BTreeSet<FaceId>),
    /// Those not decided by the maker ([`gate_except`]).
    Except(&'a BTreeSet<(FaceId, FaceId)>),
}

/// [`gate`], asking the pairs `asked` names.
fn gated_pairs(body: &Brep, asked: Asked<'_>, cx: &mut Cx<'_>) -> Result<(), OffsetError> {
    loops_hold(body)?;
    pairs_asked(body, asked, cx)
}

/// [`gate`]'s first half: every plane face's loops hold.
fn loops_hold(body: &Brep) -> Result<(), OffsetError> {
    let changes =
        |faces: Vec<FaceId>| OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces });
    for face in body.faces() {
        match plane_loops_hold(body, face.id()) {
            Loops::Hold => {}
            Loops::Touch(contact) => {
                return Err(OffsetError::WallsTouch {
                    face: face.id(),
                    contact,
                });
            }
            Loops::Fail => return Err(changes(vec![face.id()])),
        }
    }
    Ok(())
}

/// [`gate`]'s second half: no two faces of the pairs `asked` names pass through each other.
fn pairs_asked(body: &Brep, asked: Asked<'_>, cx: &mut Cx<'_>) -> Result<(), OffsetError> {
    // perf: SD106 (PF1677): with the pairs met at stations left out, #24797 y 45's shells build
    // at 21.5x the pin's op (3170 G against 148 G instructions), most of it this gate's other
    // pairs (a round's offset against a blend part's, about 50 s each).
    let met = met_at_stations(body);
    let within = |set: &BTreeSet<FaceId>, decided: &mut BTreeSet<(FaceId, FaceId)>| {
        for &a in set {
            decided.extend(set.iter().filter(|&&b| a < b).map(|&b| (a, b)));
        }
    };
    let found = match asked {
        _ if !met.is_empty() || matches!(asked, Asked::New(_, copied) if !copied.is_empty()) => {
            let mut decided = met;
            match asked {
                Asked::All => {}
                Asked::New(kept, copied) => {
                    within(kept, &mut decided);
                    within(copied, &mut decided);
                }
                Asked::Except(given) => decided.extend(given.iter().copied()),
            }
            scx_check::faces_cross_except(body, &decided, cx)
        }
        Asked::All => scx_check::faces_cross(body, cx),
        Asked::New(kept, _) => scx_check::faces_cross_new(body, kept, cx),
        Asked::Except(decided) => scx_check::faces_cross_except(body, decided, cx),
    }
    .map_err(|e| match e {
        scx_check::CheckError::Cancelled => OffsetError::Stopped,
        _ => OffsetError::Exhausted,
    })?;
    faces_verdict(&found.list, &found.undecided)
}

/// The gate's verdict on what the crossing search found: the first pair found crossing is a
/// change of topology; with none found, the first pair left undecided is
/// [`OffsetError::FacesUndecided`], naming the pair and why the search could not settle it
/// (PF2490; it was [`OffsetError::Exhausted`] whatever the cause, though most causes spend no
/// budget).
fn faces_verdict(list: &[Finding], undecided: &[Undecided]) -> Result<(), OffsetError> {
    for finding in list {
        if let Finding::FacesCross { a, b, .. } = finding {
            return Err(OffsetError::Unsupported(
                OffsetUnsupported::TopologyChanges {
                    faces: vec![*a, *b],
                },
            ));
        }
    }
    match undecided.iter().find_map(|u| match u {
        Undecided::FacesCross { a, b, why, .. } => Some((*a, *b, *why)),
        _ => None,
    }) {
        Some((a, b, why)) => Err(OffsetError::FacesUndecided { a, b, why }),
        None => Ok(()),
    }
}

/// The pairs of faces of `body` that meet along an edge the offset met at stations
/// ([`crate::stations::creases`]: a crease turning tangent at an end, met on the faces' exact
/// offsets, or a smooth edge carried), each the lower id first: decided by that construction
/// and not asked by the gate (row `PF1677`), as the thickened sheet's tangent-ended creases
/// are (row `PF1465`, [`gate_except`]). The faces meet along the station meet, which is the
/// pair's evidence that they meet nowhere else near the edge; that is sampled, not proved, and
/// the edge already owes `Owed::CreaseStations` (its record says so, which is how such an edge
/// is known here, in the offset's body and in the shell's copy of it alike). The pin asks no
/// such pair: its replacement (`OffsetExecutive`) meets the crease and its gate intersects no
/// two offsets across an edge they share. Near a tangent end the two offsets lie within the
/// coincidence of each other along the edge, and the crossing search can neither find a
/// crossing nor settle within the allowance there (#24797 y 45: two pairs undecided after
/// about 200 s each). Chosen from the body's records before anything is asked.
fn met_at_stations(body: &Brep) -> BTreeSet<(FaceId, FaceId)> {
    body.edges()
        .filter(|e| {
            e.accuracy().is_some_and(|r| {
                matches!(
                    r.basis,
                    Basis::Sampled {
                        owed: Owed::CreaseStations
                    }
                )
            })
        })
        .filter_map(|e| {
            let mut faces = e.fins().map(|fin| fin.face);
            let (a, b) = (faces.next()?, faces.next()?);
            (faces.next().is_none() && a != b).then(|| (a.min(b), a.max(b)))
        })
        .collect()
}

/// What the planar read makes of a face's loops ([`plane_loops_hold`]).
enum Loops {
    /// They make a region, or the face is left to the full check.
    Hold,
    /// Two loops (or the one loop of a face of one) touch without crossing, away from the
    /// vertices they share, or run along one another: the pin's `walls_touch`
    /// (`cut_at_crossings_refusing_touch`, solidcore#1442).
    Touch(WallContact),
    /// They cross, or the read cannot decide.
    Fail,
}

/// Whether the loops of face `f`, if it lies on a plane, make a region in the plane's own
/// coordinates (lines, arcs and circles; a face with another edge is left to the full
/// check). A region the planar read cannot decide is not taken as one. Loops that touch at a
/// vertex, as below two pins that touch along an edge (#25285), are judged there as the
/// replacement judges them ([`touching_loops_hold`]). Loops that touch anywhere else bound
/// no face there, as the pin refuses them, by how they meet ([`contact_of`]).
fn plane_loops_hold(body: &Brep, f: FaceId) -> Loops {
    let Some(face) = body.face(f) else {
        return Loops::Hold;
    };
    let Surface::Plane(pl) = face.surface() else {
        return Loops::Hold;
    };
    let fr = pl.frame();
    let Some(loops) = plane_loops(face, fr.origin(), fr.x().as_vec(), fr.y().as_vec()) else {
        return Loops::Hold;
    };
    if loops.is_empty() {
        return Loops::Hold;
    }
    let one = loops.len() == 1;
    let segs = |mut loops: Vec<Vec<Segment>>| (loops.remove(0), loops);
    let (outer, holes) = segs(loops);
    let res = body.resolution();
    if Region::new(outer, holes, res).is_ok() || touching_loops_hold(body, f) == Some(true) {
        return Loops::Hold;
    }
    // Read again (the region took them): only a face refused comes here.
    let Some((outer, loops)) =
        plane_loops(face, fr.origin(), fr.x().as_vec(), fr.y().as_vec()).map(segs)
    else {
        return Loops::Fail;
    };
    // A touch is named before any crossing, as the pin refuses it before cutting at them.
    let seg = |r: SegmentRef| match r.in_loop {
        LoopId::Outer => outer.get(r.segment),
        LoopId::Hole(i) => loops.get(i).and_then(|l| l.get(r.segment)),
    };
    let Ok(pairs) = touching_pairs(outer.clone(), loops.clone(), res) else {
        return Loops::Fail;
    };
    let tol = res.zone().mm();
    let next = |r: SegmentRef, by: isize| {
        let l = match r.in_loop {
            LoopId::Outer => &outer,
            LoopId::Hole(i) => loops.get(i)?,
        };
        let n = isize::try_from(l.len()).ok()?;
        let i = isize::try_from(r.segment).ok()?;
        l.get(usize::try_from((i + by).rem_euclid(n)).ok()?)
    };
    // A loop through the other at one of its own vertices crosses it there, as the pin's
    // loop directions read it (`loop_touches_at`): the pair is a crossing at a loop vertex,
    // refused as crossing loops are (the pin's `LoopCrossing::AtLoopVertex`), not a touch.
    let at_vertex = |a: SegmentRef, b: SegmentRef| -> Option<bool> {
        let (sa, sb) = (seg(a)?, seg(b)?);
        Some(
            crosses_at_joint(sa, next(a, -1)?, next(a, 1)?, sb, tol)
                || crosses_at_joint(sb, next(b, -1)?, next(b, 1)?, sa, tol),
        )
    };
    pairs
        .into_iter()
        .find(|&(a, b)| (one || a.in_loop != b.in_loop) && at_vertex(a, b) != Some(true))
        .and_then(|(a, b)| Some(Loops::Touch(contact_of(seg(a)?, seg(b)?, tol))))
        .unwrap_or(Loops::Fail)
}

/// Whether segment `x` (`before` and `after` its neighbours in its loop) passes through
/// segment `y` at one of its ends: that end lies within `tol` of `y`, away from `y`'s own
/// ends, and the loop arrives on one side of `y` and leaves on the other (each by more than
/// the rounding of its turn). `false` where `y` is not a line, an arc or a circle.
fn crosses_at_joint(x: &Segment, before: &Segment, after: &Segment, y: &Segment, tol: f64) -> bool {
    let ends = [
        (x.start(), before.derivative_at(1.0), x.derivative_at(0.0)),
        (x.end(), x.derivative_at(1.0), after.derivative_at(0.0)),
    ];
    ends.into_iter().any(|(p, into, out)| {
        if (p - y.start()).length() <= tol || (p - y.end()).length() <= tol {
            return false;
        }
        let Some(along) = tangent_on(y, p, tol) else {
            return false;
        };
        let turn = |d: Vec2| {
            let t = along.x * d.y - along.y * d.x;
            let floor = 64.0 * f64::EPSILON * along.length() * d.length();
            if t > floor {
                1
            } else if t < -floor {
                -1
            } else {
                0
            }
        };
        // arriving from the side of `-into`, leaving to the side of `out`
        let (from, to) = (-turn(into), turn(out));
        from != 0 && to != 0 && from != to
    })
}

/// The direction `y` runs at `p`, where `p` lies within `tol` of it: a line's, or an arc's or
/// a circle's tangent the way it turns. `None` for another kind, or where `p` is off it.
fn tangent_on(y: &Segment, p: Point2, tol: f64) -> Option<Vec2> {
    match *y {
        Segment::Line { start, end } => {
            let d = end - start;
            let len = d.length();
            let v = p - start;
            let along = d.dot(v) / len;
            let off = (d.x * v.y - d.y * v.x).abs() / len;
            (len > tol && off <= tol && along > -tol && along < len + tol).then_some(d)
        }
        Segment::Arc { centre, sense, .. } | Segment::Circle { centre, sense, .. } => {
            let (_, r, a0, sweep) = arc_span(y)?;
            let v = p - centre;
            let on = (v.length() - r).abs() <= tol
                && (scx_num::fmath::atan2(v.y, v.x) - a0).rem_euclid(2.0 * core::f64::consts::PI)
                    <= sweep + tol / r;
            let ccw = Vec2::new(-v.y, v.x);
            on.then_some(match sense {
                Sense::Forward => ccw,
                Sense::Reversed => -ccw,
            })
        }
        _ => None,
    }
}

/// How two segments that touch without crossing meet: [`WallContact::RunAlong`] where they
/// lie on one line or one circle (within `tol`) and share more than `tol` of it, the pin's
/// overlap solution; [`WallContact::Touch`] otherwise.
fn contact_of(a: &Segment, b: &Segment, tol: f64) -> WallContact {
    let along = match (a, b) {
        (
            Segment::Line {
                start: a0, end: a1, ..
            },
            Segment::Line {
                start: b0, end: b1, ..
            },
        ) => {
            let d = *b1 - *b0;
            let len = d.length();
            len > tol && {
                let u = d / len;
                let off = |p: Point2| {
                    let v = p - *b0;
                    (u.x * v.y - u.y * v.x).abs()
                };
                let at = |p: Point2| u.dot(p - *b0);
                let (s0, s1) = (at(*a0), at(*a1));
                off(*a0) <= tol
                    && off(*a1) <= tol
                    && s0.max(s1).min(len) - s0.min(s1).max(0.0) > tol
            }
        }
        _ => match (arc_span(a), arc_span(b)) {
            (Some((ca, ra, a0, sa)), Some((cb, rb, b0, sb))) => {
                (ca - cb).length() <= tol
                    && (ra - rb).abs() <= tol
                    && shared_turn(a0, sa, b0, sb) * ra.max(rb) > tol
            }
            _ => false,
        },
    };
    if along {
        WallContact::RunAlong
    } else {
        WallContact::Touch
    }
}

/// An arc's or circle's centre, radius, start angle and counter-clockwise sweep; `None` for
/// another kind.
fn arc_span(s: &Segment) -> Option<(Point2, f64, f64, f64)> {
    let tau = 2.0 * core::f64::consts::PI;
    match *s {
        Segment::Circle {
            centre,
            radius,
            seam,
            ..
        } => {
            let from = if seam == UnitVec2::X {
                0.0
            } else {
                scx_num::fmath::atan2(seam.y, seam.x)
            };
            Some((centre, radius, from, tau))
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let angle = |p: Point2| {
                let v = p - centre;
                scx_num::fmath::atan2(v.y, v.x)
            };
            let (from, to) = match sense {
                Sense::Forward => (start, end),
                Sense::Reversed => (end, start),
            };
            let a0 = angle(from);
            let sweep = (angle(to) - a0).rem_euclid(tau);
            Some((centre, (start - centre).length(), a0, sweep))
        }
        _ => None,
    }
}

/// The angle two counter-clockwise spans of one circle share (`a0` and `b0` their starts,
/// `sa` and `sb` their sweeps, each at most a turn): the larger of the two overlaps, one
/// span taken from where the other starts each way round.
fn shared_turn(a0: f64, sa: f64, b0: f64, sb: f64) -> f64 {
    let tau = 2.0 * core::f64::consts::PI;
    // `b`'s start from `a`'s, and `a`'s from `b`'s, counter-clockwise in [0, tau).
    let ab = (b0 - a0).rem_euclid(tau);
    let ba = (a0 - b0).rem_euclid(tau);
    (sa - ab).min(sb).max(0.0).max((sb - ba).min(sa).max(0.0))
}

/// The loops of a plane face as segments in the coordinates `((p - o).x, (p - o).y)` of
/// orthonormal `x, y` in its plane (lines, arcs and circles), in the face's loop order;
/// `None` for another edge.
pub(crate) fn plane_loops(
    face: Face<'_>,
    o: Point3,
    x: Vec3,
    y: Vec3,
) -> Option<Vec<Vec<Segment>>> {
    let z = x.cross(y);
    let at = |p: Point3| Point2::new((p - o).dot(x), (p - o).dot(y));
    let mut loops: Vec<Vec<Segment>> = Vec::new();
    for lp in face.loops() {
        let mut segs = Vec::new();
        for u in lp.uses() {
            let (s, e) = (u.start().point(), u.end().point());
            let seg = match u.edge().shape() {
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                } => Segment::line(at(s), at(e)),
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } => {
                    let turn = c.frame().z().as_vec().dot(z) * c.sense().sign() * u.sense().sign();
                    let sense = if turn > 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    let centre = at(c.frame().origin());
                    if u.start().id() == u.end().id() {
                        Segment::circle(centre, c.radius().mm(), sense)
                    } else {
                        Segment::arc(centre, at(s), at(e), sense)
                    }
                }
                _ => return None,
            };
            segs.push(seg);
        }
        loops.push(segs);
    }
    Some(loops)
}

/// Whether `s` is a closed-form surface, its offset exact: met with a net's exact offset at
/// stations as one ([`crate::stations::creases`]).
fn is_closed_form(s: &Surface) -> bool {
    matches!(
        s,
        Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    #[test]
    fn walls_that_share_a_stretch_run_along_and_others_touch() {
        let tol = 1e-6;
        let line = |a: Point2, b: Point2| Segment::line(a, b);
        // Collinear lines sharing 2 of their length; end to end, and tangent to a circle.
        let along = contact_of(
            &line(p(0.0, 0.0), p(5.0, 0.0)),
            &line(p(7.0, 0.0), p(3.0, 0.0)),
            tol,
        );
        assert_eq!(along, WallContact::RunAlong);
        let ends = contact_of(
            &line(p(0.0, 0.0), p(5.0, 0.0)),
            &line(p(5.0, 0.0), p(9.0, 0.0)),
            tol,
        );
        assert_eq!(ends, WallContact::Touch);
        let tangent = contact_of(
            &line(p(0.0, 0.0), p(5.0, 0.0)),
            &Segment::circle(p(2.0, 1.0), 1.0, Sense::Forward),
            tol,
        );
        assert_eq!(tangent, WallContact::Touch);
        // Arcs of one circle: a quarter and a half overlapping by a quarter turn, either way
        // round; and two quarters meeting end to end.
        let arc = |a: Point2, b: Point2, s| Segment::arc(p(0.0, 0.0), a, b, s);
        let shared = contact_of(
            &arc(p(1.0, 0.0), p(0.0, 1.0), Sense::Forward),
            &arc(p(-1.0, 0.0), p(1.0, 0.0), Sense::Reversed),
            tol,
        );
        assert_eq!(shared, WallContact::RunAlong);
        let met = contact_of(
            &arc(p(1.0, 0.0), p(0.0, 1.0), Sense::Forward),
            &arc(p(0.0, 1.0), p(-1.0, 0.0), Sense::Forward),
            tol,
        );
        assert_eq!(met, WallContact::Touch);
        // A circle and an arc of it.
        let whole = contact_of(
            &Segment::circle(p(0.0, 0.0), 1.0, Sense::Reversed),
            &arc(p(0.0, -1.0), p(1.0, 0.0), Sense::Forward),
            tol,
        );
        assert_eq!(whole, WallContact::RunAlong);
    }

    #[test]
    fn a_pair_left_undecided_is_named_not_exhausted() {
        use scx_check::Why;
        let (a, b) = (FaceId::from_raw(3), FaceId::from_raw(7));
        let undecided = |why| Undecided::FacesCross {
            a,
            b,
            depth: scx_surface::Bracket::new(0.0, f64::INFINITY).unwrap(),
            allowed: Length::from_mm(1e-3),
            why,
        };
        // Nothing found, nothing undecided: the gate passes.
        assert_eq!(faces_verdict(&[], &[]), Ok(()));
        // An undecided pair is refused with the pair and its cause, whichever the cause.
        for why in [
            Why::Exhausted,
            Why::Tangent,
            Why::AtAllowance,
            Why::Enclosure,
        ] {
            assert_eq!(
                faces_verdict(&[], &[undecided(why)]),
                Err(OffsetError::FacesUndecided { a, b, why })
            );
        }
        // Other undecided questions are not this gate's.
        assert_eq!(
            faces_verdict(
                &[],
                &[Undecided::ShellsTouch {
                    a,
                    b,
                    allowed: Length::from_mm(1e-3),
                    why: Why::Tangent
                }]
            ),
            Ok(())
        );
    }
}
