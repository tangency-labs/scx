// Written for solidcorex. Apache-2.0.
//! Features taken off a body in turn, each by [`delete_faces`](crate::delete_faces)' closure,
//! and those that do not come off kept: the pin's feature executive
//! (`blend/feature_executive.rs`, `FeatureExecutive::do_defeature`, `take_off`).
//!
//! Each [`Feature`] is a set of faces and how its gap closes ([`Rebuild`]). The features come
//! off in the order given, each from the body the ones before it left, and the changes compose
//! ([`Changes::then`](scx_brep::Changes::then)). A feature whose deletion is refused stays in
//! the body and is reported as a [`Skipped`] item, its refusal the cause: the pin's kept
//! feature and its limit. When none comes off, the call is refused with the first kept
//! feature's refusal, as the pin refuses with its limit. An unsupported closure, a defect and
//! the stop flag end the call: the input is read only, so the base is as it was (the pin puts
//! its snapshot back).
//!
//! The features are one request (docs/07 §12, PF2799): each is named in the body given, and
//! an earlier feature's heal does not drop a later one's pick. Before it comes off, each
//! feature's faces and loop edges are read in the body the earlier ones left as the entities
//! descending from them ([`scx_bodyq::descendants`] over the composed changes): a face the
//! heal joined to another face of the same feature (a slot's heal joining the pad's top
//! across it) is the face they became, a face already taken off is honoured and left out, and
//! a feature every face of which is gone so has come off. A pick joined to a face the feature
//! is not named by, or a loop edge with no descendant, has nothing that takes its place alone:
//! the call is refused with [`LocalRefusal::PickTaken`] naming it, never skipped. A feature
//! named by a face or a loop edge not in the body given fails on its own and is kept
//! ([`LocalRefusal::NoFace`], [`DeleteRefusal::NotALoopEdge`]). The pin removes the features
//! one after another from the base it edits in place and has no such reading.
//!
//! A feature may be named by its faces, or by a seed face and the loop edges that cut it from
//! the body ([`Feature::bounded_by`], the pin's `add_feature_with_edges`).
//!
//! A feature's reach bounds how far its neighbours grow (the pin's base extension distance,
//! `base_ext_dist`): each neighbour takes it in [`crate::delete_faces_within`], so a reach that
//! does not close the gap is refused there. A feature with no reach takes the pin's automatic
//! distance, twice the largest side of its loop edges' box, which every closure measures its
//! growth against. The pin's
//! `ExtensionWithinTolerance` (an extension inside the loop vertices' identity radius) is
//! SMLib's vertex tolerance and has no counterpart.
//!
//! [`separate`] takes one feature off and gives its own body as well, the pin's feature B-rep
//! (`partition_feature`, `into_feature_breps`): the material the closure filled where the
//! feature was cut in (the body after less the body before) and the material it stood out with
//! (the body before less the body after), each by [`scx_boolean::boolean`].
//!
//! A base left open ([`Rebuild::None`], the pin's `None`, for the gap or one loop of it) is open
//! where the feature's faces were, and a feature body left open ([`FeatureBody::Open`]) is the faces with an empty
//! patch: either way no material lies between the two, so `filled` and `stood` are empty, as
//! the pin's open feature B-rep has no volume.
//!
//! A feature's own patch (the pin's `ExtendSurface` on the feature B-rep, `ext_surface_rebuild`
//! with the feature's faces as the neighbours) is built by deleting every other face of the
//! feature's piece, so the feature's faces run on to close the gap (`own_closed`). It is the
//! feature's body for [`FeatureBody::Extended`] (left open where the faces do not close the
//! gap, as the pin leaves its feature B-rep unrebuilt), and with [`Rebuild::FromFeature`] (the
//! pin's base `FromOtherBrep`) the base is the body less that feature body: refused where the
//! faces do not close the gap, as the pin's call is. The feature's loops capped by their
//! planes instead (the pin's `PlanarCap` on the feature B-rep, under any base rebuild) is
//! [`FeatureBody::Capped`], built the same way with each gap cycle capped.
//!
//! A feature cut in (a dimple, a pocket) has its own faces close the gap on the side they
//! look away from: its own body is the hollow they bound, turned the right way out as the
//! pin's `stitch_and_orient` orients its feature B-rep (`Draft::turn_inside_out`, decided by
//! the orientation check's volume sign before the finish). That body is [`Separated::filled`],
//! and a base closed by it ([`Rebuild::FromFeature`]) is the body with the hollow added.
//!
//! A loop may close otherwise than the feature's rebuild says ([`Feature::loop_closed_by`], the
//! pin's per-loop `base_rb_type`): capped, run on or left open (the pin's empty patch), under a
//! gap closed or left open either way.
//!
//! A loop closed by the feature's own patch ([`Rebuild::FromFeature`] for the loop, or for the
//! gap with loops of its own) is the deleted face's own surface inside it, where it is one of
//! that face's inner loops (the pin's per-loop `FromOtherBrep`, PF2133, PF2134): one deletion,
//! no Boolean. Not ported: such a loop over several feature faces run on past it (PF2133
//! step 2), per-loop feature rebuild types, and crossing patches joined
//! (`trimmed_crossing_base_patches`, `join_patches`).

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{Step, descendants};
use scx_brep::op::{Cx, Done, Report, Skipped};
use scx_brep::{Brep, Changes, Draft, EdgeId, Entity, EntityChanges, FaceId};
use scx_num::extent3d::Extent3d;
use scx_num::units::Length;

use scx_boolean::{BooleanError, BooleanOp};

use crate::delete::{DeleteRefusal, Deleted, Facing, Rebuild, delete_by, delete_facing};
use crate::error::{LocalDefect, LocalError, LocalRefusal};
use crate::replace::absent;

/// A feature to take off: its faces and how the gap they leave closes.
#[derive(Clone, Debug, PartialEq)]
pub struct Feature {
    /// The faces, each once.
    pub faces: Vec<FaceId>,
    /// How the gap closes.
    pub rebuild: Rebuild,
    /// How far each neighbour of the faces may grow to close the gap, or without bound: each
    /// neighbour's reach in [`crate::delete_faces_within`]. The pin has no such limit: its
    /// base extension distance (`base_ext_dist`) only sizes the surfaces it extends while it
    /// builds the patch.
    pub reach: Option<Length>,
    /// How the feature's own body ([`separate`]) is closed, the pin's `feature_rb_type`.
    pub body: FeatureBody,
    /// Loops closed otherwise than [`Self::rebuild`] says, each named by one of its edges
    /// (the pin's per-loop `base_rb_type`, `add_feature_with_loops`, `set_base_rb_types`):
    /// [`Feature::loop_closed_by`].
    pub loops: Vec<(EdgeId, Rebuild)>,
}

/// How a feature's own body is closed (the pin's `feature_rb_type`), for [`separate`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum FeatureBody {
    /// By the base's patch, the pin's `FromOther` (and its feature rebuild of the base's own
    /// kind, which builds the same patch): the material between the body and the base.
    #[default]
    FromBase,
    /// Left open, the pin's `None` (an empty patch): the feature's faces enclose nothing, so
    /// [`Separated::filled`] and [`Separated::stood`] are empty. A feature closed by an open
    /// base's patch ([`Rebuild::None`] with [`FeatureBody::FromBase`]) is open too: that patch
    /// is empty.
    Open,
    /// By the feature's own faces running on past its loops, the pin's `ExtendSurface` on the
    /// feature B-rep (`ext_surface_rebuild` with the feature's faces as the neighbours):
    /// `own_closed`. Where they do not close the gap the body is left open, as the pin
    /// leaves the feature B-rep unrebuilt.
    Extended,
    /// By each of the feature's loops capped by its plane, the pin's `PlanarCap` on the
    /// feature B-rep (`planar_cap_rebuild` over the feature's loop edges), whatever closes the
    /// base: `own_closed` with each gap cycle capped. Where a loop lies in no plane the body is
    /// left open, as the pin leaves the feature B-rep unrebuilt.
    Capped,
}

impl Feature {
    /// `faces`, the gap closed by the neighbours running on ([`Rebuild::Extend`]).
    #[must_use]
    pub const fn extended(faces: Vec<FaceId>) -> Self {
        Self {
            faces,
            rebuild: Rebuild::Extend,
            reach: None,
            body: FeatureBody::FromBase,
            loops: Vec::new(),
        }
    }

    /// `faces`, each gap cycle capped by its plane ([`Rebuild::PlanarCap`]).
    #[must_use]
    pub const fn capped(faces: Vec<FaceId>) -> Self {
        Self {
            faces,
            rebuild: Rebuild::PlanarCap,
            reach: None,
            body: FeatureBody::FromBase,
            loops: Vec::new(),
        }
    }

    /// This feature with the gap cycle holding `edge` (one of its loop edges) closed as
    /// `rebuild` says, whatever [`Self::rebuild`] says for the others: the pin's per-loop
    /// rebuild type (`add_feature_with_loops`, `set_base_rb_types`). A loop may be capped
    /// ([`Rebuild::PlanarCap`]), run on ([`Rebuild::Extend`]) or left open ([`Rebuild::None`],
    /// the pin's empty patch: the body is open there) under a gap closed or left open either
    /// way, or closed by the feature's own face ([`Rebuild::FromFeature`], the pin's per-loop
    /// `FromOtherBrep`, under any gap rebuild, PF2133, PF2134): that face's surface inside the
    /// loop, where the loop is one of its inner loops; else
    /// [`DeleteUnsupported::LoopRebuild`](crate::delete::DeleteUnsupported::LoopRebuild).
    /// An edge on no gap cycle is refused ([`DeleteRefusal::NotALoopEdge`]), as are two edges
    /// of one cycle given different rebuilds ([`DeleteRefusal::LoopRebuildsDiffer`]).
    #[must_use]
    pub fn loop_closed_by(mut self, edge: EdgeId, rebuild: Rebuild) -> Self {
        self.loops.push((edge, rebuild));
        self
    }

    /// This feature with its neighbours grown at most `reach`.
    #[must_use]
    pub const fn within(mut self, reach: Length) -> Self {
        self.reach = Some(reach);
        self
    }
}

impl Feature {
    /// The feature `loop_edges` cut from `body` on `seed`'s side, its gap closed as `rebuild`
    /// says (the pin's `add_feature_with_edges` and `collect_faces`): the faces reached from
    /// `seed` across edges not in `loop_edges`. Each loop edge must have two fins, one on a
    /// face reached and one on a face not, so the loops split the body in two. The pin's
    /// sorting of the edges into chains (`fix_edge_chain_list`) is for its per-loop patches;
    /// the deletion finds the gap's cycles itself.
    ///
    /// # Errors
    ///
    /// [`LocalRefusal::NoFace`] and [`LocalRefusal::NoEdge`] for ids not in `body`;
    /// [`DeleteRefusal::LoopDoesNotSplit`] for a loop edge that does not part the faces
    /// reached from the rest (the pin's `LoopDoesNotSplitBody`, where its `add_feature`
    /// makes no feature).
    pub fn bounded_by(
        body: &Brep,
        seed: FaceId,
        loop_edges: &[EdgeId],
        rebuild: Rebuild,
    ) -> Result<Self, LocalError> {
        if body.face(seed).is_none() {
            return Err(LocalRefusal::NoFace(seed).into());
        }
        let cut: BTreeSet<EdgeId> = loop_edges.iter().copied().collect();
        for &e in &cut {
            if body.edge(e).is_none() {
                return Err(LocalRefusal::NoEdge(e).into());
            }
        }
        let mut reached = BTreeSet::from([seed]);
        let mut todo = vec![seed];
        while let Some(f) = todo.pop() {
            let face = body.face(f).ok_or_else(|| absent(f.into()))?;
            for u in face.uses() {
                let e = u.record().edge;
                if cut.contains(&e) {
                    continue;
                }
                let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
                for fin in edge.fins() {
                    if reached.insert(fin.face) {
                        todo.push(fin.face);
                    }
                }
            }
        }
        for &e in &cut {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
            let split = matches!(fins.as_slice(), [a, b]
                if reached.contains(a) != reached.contains(b));
            if !split {
                return Err(DeleteRefusal::LoopDoesNotSplit { edge: e }.into());
            }
        }
        Ok(Self {
            faces: reached.into_iter().collect(),
            rebuild,
            reach: None,
            body: FeatureBody::FromBase,
            loops: Vec::new(),
        })
    }
}

/// `body` with `features` taken off in turn, each read in the body the earlier ones left
/// (module docs). The report's skipped items are the kept features, by index into
/// `features`, each with its refusal (round 0); its work is the deletions'.
///
/// # Errors
///
/// - [`LocalRefusal::NoFaces`] for no features; when no feature comes off, the first kept
///   feature's refusal.
/// - [`LocalRefusal::PickTaken`] for a pick an earlier feature took away or joined to a face
///   its own feature is not named by.
/// - A deletion's [`LocalError::Unsupported`], [`LocalError::Defect`] and
///   [`LocalError::Stopped`], as [`crate::delete_faces`].
pub fn defeature(
    body: &Brep,
    features: &[Feature],
    cx: &mut Cx<'_>,
) -> Result<Done<LocalRefusal>, LocalError> {
    if features.is_empty() {
        return Err(LocalRefusal::NoFaces.into());
    }
    let mut made: Option<Done<LocalRefusal>> = None;
    let mut kept: Vec<Skipped<LocalRefusal>> = Vec::new();
    let mut work = 0_u64;
    for (item, asked) in features.iter().enumerate() {
        let (now, feature) = match &made {
            None => (body, Named::Now(asked.clone())),
            Some(d) => (&d.body, named_now(body, &d.changes, &d.body, asked, item)?),
        };
        let feature = match feature {
            Named::Now(f) => f,
            // every face already taken off by the features before it
            Named::Off => continue,
            Named::Kept(cause) => {
                kept.push(Skipped {
                    item,
                    round: 0,
                    cause,
                });
                continue;
            }
        };
        match off(now, &feature, cx) {
            Ok(next) => {
                work = work.saturating_add(next.report.work);
                let mut raised = next.report.raised;
                let changes = match made {
                    None => next.changes,
                    Some(was) => {
                        raised.extend(was.report.raised);
                        was.changes.then(next.changes, &next.body, |o| o)
                    }
                };
                made = Some(Done::new(
                    next.body,
                    changes,
                    Report::new(Vec::new(), Vec::new(), raised, work),
                ));
            }
            Err(LocalError::Refused(cause)) => kept.push(Skipped {
                item,
                round: 0,
                cause,
            }),
            Err(e) => return Err(e),
        }
    }
    let Some(done) = made else {
        let first = kept.into_iter().next().map(|k| k.cause);
        return Err(first.unwrap_or(LocalRefusal::NoFaces).into());
    };
    Ok(Done::new(
        done.body,
        done.changes,
        Report::new(done.report.warnings, kept, done.report.raised, work),
    ))
}

/// A feature of a [`defeature`] call as it names the body the features before it left.
enum Named {
    /// The feature, by the entities descending from its picks.
    Now(Feature),
    /// Every face of it already taken off by the features before it.
    Off,
    /// A face or loop edge not in the body given: the feature fails on its own.
    Kept(LocalRefusal),
}

/// The face changes of `c`.
const fn faces_of(c: &Changes) -> &EntityChanges<FaceId> {
    &c.faces
}

/// `feature` (the call's `item`), named in `body`, read in `now`, which `changes` made of
/// `body` (module docs, docs/07 §12): each face as the faces descending from it, each loop
/// edge as the edges descending from it.
///
/// # Errors
///
/// [`LocalRefusal::PickTaken`] for a face whose descendant also descends from a face of
/// `body` the feature is not named by, or a loop edge with no descendant.
fn named_now(
    body: &Brep,
    changes: &Changes,
    now: &Brep,
    feature: &Feature,
    item: usize,
) -> Result<Named, LocalError> {
    if let Some(&f) = feature.faces.iter().find(|&&f| body.face(f).is_none()) {
        return Ok(Named::Kept(LocalRefusal::NoFace(f)));
    }
    if let Some(&(e, _)) = feature.loops.iter().find(|l| body.edge(l.0).is_none()) {
        return Ok(Named::Kept(LocalRefusal::Delete(
            DeleteRefusal::NotALoopEdge { edge: e },
        )));
    }
    let history = [Step::Edit(changes)];
    let mine: BTreeSet<FaceId> = feature.faces.iter().copied().collect();
    // What the faces the feature is not named by became: a pick's face among them was
    // joined to one of those, and taking it off would take off more than was asked.
    let others = body
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !mine.contains(f));
    let others = descendants(others, &history, faces_of);
    // in the order named, each once
    let mut faces = Vec::new();
    for &f in &feature.faces {
        for d in descendants([f], &history, faces_of) {
            if now.face(d).is_none() || faces.contains(&d) {
                continue;
            }
            if others.contains(&d) {
                return Err(LocalRefusal::PickTaken {
                    feature: item,
                    pick: Entity::Face(f),
                }
                .into());
            }
            faces.push(d);
        }
    }
    if faces.is_empty() && !feature.faces.is_empty() {
        return Ok(Named::Off);
    }
    let mut loops = Vec::new();
    for &(e, rebuild) in &feature.loops {
        let now_e: Vec<EdgeId> = descendants([e], &history, |c| &c.edges)
            .into_iter()
            .filter(|&d| now.edge(d).is_some())
            .collect();
        if now_e.is_empty() {
            return Err(LocalRefusal::PickTaken {
                feature: item,
                pick: Entity::Edge(e),
            }
            .into());
        }
        loops.extend(now_e.into_iter().map(|d| (d, rebuild)));
    }
    Ok(Named::Now(Feature {
        faces,
        loops,
        ..feature.clone()
    }))
}

/// A feature taken off and the body it was ([`separate`]).
#[derive(Debug)]
pub struct Separated {
    /// The body with the feature off.
    pub base: Done<Deleted>,
    /// The material the closure filled, where the feature was cut in (a hole's, a pocket's):
    /// the base less the body. Empty where the feature only stood out.
    pub filled: Brep,
    /// The material the feature stood out with (a boss's): the body less the base. Empty where
    /// the feature was only cut in.
    pub stood: Brep,
}

/// `feature` taken off `body`, and its own body (module docs): the pin's partitioned feature
/// B-rep, which its caller takes with `into_feature_breps`.
///
/// # Errors
///
/// The deletion's, as [`crate::delete_faces`]; [`LocalError::Boolean`] for a Boolean that
/// does not finish, its cause as it is.
pub fn separate(body: &Brep, feature: &Feature, cx: &mut Cx<'_>) -> Result<Separated, LocalError> {
    let base = off(body, feature, cx)?;
    let empty = |cx: &mut Cx<'_>| {
        Draft::new()
            .finish(cx.doc)
            .map(|(b, _)| b)
            .map_err(|u| LocalError::Defect(LocalDefect::Finish(u.cause)))
    };
    // A base left open (the whole gap, or a loop of it, PF2132) has an edge on one face.
    let left =
        feature.rebuild == Rebuild::None || feature.loops.iter().any(|l| l.1 == Rebuild::None);
    let open_base = feature.body == FeatureBody::FromBase
        && left
        && base.body.edges().any(|e| e.fins().count() == 1);
    if open_base || feature.body == FeatureBody::Open {
        // An open base's patch, or an open feature body, encloses nothing (module docs).
        return Ok(Separated {
            filled: empty(cx)?,
            stood: empty(cx)?,
            base,
        });
    }
    // The feature's own patch, not the base's: its body is what its faces close. With the
    // base closed by the feature's own run-on patch, the base's difference is that body.
    let own = match (feature.body, feature.rebuild) {
        (FeatureBody::Capped, _) => Some(Rebuild::PlanarCap),
        (FeatureBody::Extended, r) if r != Rebuild::FromFeature => Some(Rebuild::Extend),
        _ => None,
    };
    if let Some(own) = own {
        let (filled, stood) = match own_closed(body, feature, own, cx) {
            Ok(Own::Stood(f)) => (empty(cx)?, f),
            Ok(Own::Hollow(h)) => (h, empty(cx)?),
            // the pin's feature B-rep left unrebuilt: open, no volume
            Err(LocalError::Refused(_)) => (empty(cx)?, empty(cx)?),
            Err(e) => return Err(e),
        };
        return Ok(Separated {
            base,
            filled,
            stood,
        });
    }
    let filled = less(&base.body, body, cx)?;
    let stood = less(body, &base.body, cx)?;
    Ok(Separated {
        base,
        filled,
        stood,
    })
}

/// `feature` taken off `body`: its gap closed by [`delete_by`] as its [`Rebuild`] says, or for
/// [`Rebuild::FromFeature`] by the feature's own patch (`own_closed`): the body less the
/// feature's own body, which the feature stood out with, or for a feature cut in the body
/// with the hollow its own faces close added.
fn off(body: &Brep, feature: &Feature, cx: &mut Cx<'_>) -> Result<Done<Deleted>, LocalError> {
    // A loop of its own closes each cycle as it says, the rest by the feature's own surface
    // (PF2134): one deletion, no Boolean of the feature's whole body.
    if feature.rebuild != Rebuild::FromFeature || !feature.loops.is_empty() {
        let (reach, strict) = reach_of(body, feature);
        return delete_by(
            body,
            &feature.faces,
            &reach,
            strict,
            (feature.rebuild, &feature.loops),
            cx,
        );
    }
    let (own, op) = match own_closed(body, feature, Rebuild::Extend, cx)? {
        Own::Stood(own) => (own, BooleanOp::Subtract),
        Own::Hollow(own) => (own, BooleanOp::Union),
    };
    match scx_boolean::boolean(body, &own, op, cx) {
        Ok(done) => Ok(Done::new(
            done.body,
            done.changes,
            Report::new(
                done.report.warnings,
                Vec::new(),
                done.report.raised,
                done.report.work,
            ),
        )),
        Err(BooleanError::Cancelled) => Err(LocalError::Stopped),
        Err(e) => Err(LocalError::Boolean(e)),
    }
}

/// A feature's own body closed by its own faces (`own_closed`).
enum Own {
    /// The material the feature stood out with, closed by its faces.
    Stood(Brep),
    /// The hollow the faces close on the side they look away from, turned the right way
    /// out: the feature was cut in (the pin's oriented feature B-rep of a cut-in feature).
    Hollow(Brep),
}

/// `feature`'s own body closed by its faces past its loops, as `rebuild` says: the pin's
/// rebuild of the feature B-rep, whose gap neighbours are the feature's faces
/// (`ext_surface_rebuild` for [`Rebuild::Extend`], `planar_cap_rebuild` for
/// [`Rebuild::PlanarCap`]). Here every other face of the feature's piece of `body` is deleted
/// ([`delete_facing`], either way out), so the feature's faces are the neighbours that close
/// the gap; the reach is the feature's, or the pin's automatic distance (`feat_ext_dist`) over
/// the same loops. A region the closure leaves inside out is turned the right way out before
/// the finish: [`Own::Hollow`].
///
/// # Errors
///
/// The deletion's: a refusal where the faces do not close the gap (the pin's "do not
/// enclose it") or a loop lies in no plane.
fn own_closed(
    body: &Brep,
    feature: &Feature,
    rebuild: Rebuild,
    cx: &mut Cx<'_>,
) -> Result<Own, LocalError> {
    let rest = rest_of(body, &feature.faces)?;
    let mut reach = BTreeMap::new();
    let strict = feature.reach.is_some();
    let r = match feature.reach {
        Some(r) => Some(r),
        None => loop_box(body, &feature.faces).map(|b| Length::from_mm(2.0 * b.max_length())),
    };
    if let Some(r) = r {
        reach = neighbours(body, &rest, r);
    }
    let (done, turned) = delete_facing(
        body,
        &rest,
        &reach,
        strict,
        (rebuild, &[]),
        Facing::Either,
        cx,
    )?;
    Ok(if turned {
        Own::Hollow(done.body)
    } else {
        Own::Stood(done.body)
    })
}

/// The faces of `faces`' piece of `body` (those reached from them across edges) not among
/// them; [`LocalRefusal::NoFace`] for a face not in `body`.
fn rest_of(body: &Brep, faces: &[FaceId]) -> Result<Vec<FaceId>, LocalError> {
    if let Some(&f) = faces.iter().find(|&&f| body.face(f).is_none()) {
        return Err(LocalRefusal::NoFace(f).into());
    }
    let mine: BTreeSet<FaceId> = faces.iter().copied().collect();
    let mut reached = mine.clone();
    let mut todo: Vec<FaceId> = faces.to_vec();
    while let Some(f) = todo.pop() {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        for u in face.uses() {
            let e = u.record().edge;
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            for fin in edge.fins() {
                if reached.insert(fin.face) {
                    todo.push(fin.face);
                }
            }
        }
    }
    Ok(reached.difference(&mine).copied().collect())
}

/// `a` less `b`.
fn less(a: &Brep, b: &Brep, cx: &mut Cx<'_>) -> Result<Brep, LocalError> {
    match scx_boolean::boolean(a, b, BooleanOp::Subtract, cx) {
        Ok(done) => Ok(done.body),
        Err(BooleanError::Cancelled) => Err(LocalError::Stopped),
        Err(e) => Err(LocalError::Boolean(e)),
    }
}

/// The reach each neighbour of `feature` takes, and whether it binds every closure. A feature
/// with no reach takes the pin's automatic distance, twice the largest side of its loop
/// edges' box (`extension_distance`), for the closures that measure their growth; the others
/// do not yet, and grow without bound there.
fn reach_of(body: &Brep, feature: &Feature) -> (BTreeMap<FaceId, Length>, bool) {
    if let Some(r) = feature.reach {
        return (neighbours(body, &feature.faces, r), true);
    }
    let reach = loop_box(body, &feature.faces).map_or_else(BTreeMap::new, |b| {
        neighbours(body, &feature.faces, Length::from_mm(2.0 * b.max_length()))
    });
    (reach, false)
}

/// The box of the edges `faces` share with the faces left, their loops.
fn loop_box(body: &Brep, faces: &[FaceId]) -> Option<Extent3d> {
    let mut loop_box: Option<Extent3d> = None;
    for &f in faces {
        let Some(face) = body.face(f) else { continue };
        for u in face.uses() {
            let Some(edge) = body.edge(u.record().edge) else {
                continue;
            };
            if edge.fins().all(|fin| faces.contains(&fin.face)) {
                continue;
            }
            if let Some(b) = edge.bounding_box() {
                loop_box = Some(loop_box.map_or(b, |x| x.union(b)));
            }
        }
    }
    loop_box
}

/// Each face sharing an edge with `faces` and not among them, with `reach`.
fn neighbours(body: &Brep, faces: &[FaceId], reach: Length) -> BTreeMap<FaceId, Length> {
    let mut out = BTreeMap::new();
    for &f in faces {
        let Some(face) = body.face(f) else { continue };
        for u in face.uses() {
            let Some(edge) = body.edge(u.record().edge) else {
                continue;
            };
            for fin in edge.fins() {
                if !faces.contains(&fin.face) {
                    out.insert(fin.face, reach);
                }
            }
        }
    }
    out
}
