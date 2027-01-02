// Written for solidcorex. Apache-2.0.
//! A flat moved beside a hollow round that runs into the next round in an S, no wall between them (#3771).
//!
//! The round in the inside corner goes with the flat, as [`super::foot`]'s rounds do, but no translation
//! takes it along: the face it rests on is itself a round, which stays. It rolls along that one, and where
//! the two part a wall opens between them ([`crate::s_joint`]). A round on an outside edge stays, here
//! as there.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanError, with_rounds};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::budget::Budget;
use scx_num::math::Affine;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use super::unread::pay;
use super::{MoveRefusal, Moved, foot};
use crate::draft::out_side;
use crate::error::LocalError;
use crate::replace::{Offsetting, absent, replace_faces_walled};
use crate::runs_on::Meter;
use crate::s_joint::{Opening, SJoint, edge_look, met};

/// A hollow round beside the moved flat, how far that rises, and the S it makes.
type Hollow = (FaceId, FaceId, f64, SJoint);

/// The move by `t` of the flat faces `moved`, where a round in an inside corner of one runs into the next in
/// an S; `None` where none does. Other rounds in their inside corners slide along their walls with them.
///
/// perf: one unit for each use of a moved flat, each fin across it and each use of a round there.
///
/// # Errors
///
/// [`MoveRefusal::TouchesBlend`] with the rounds that do not come to rest; those of the replacement; the
/// budget's end and a stop.
pub(super) fn s_foot(
    body: &Brep,
    moved: &BTreeSet<FaceId>,
    t: Vec3,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, LocalError> {
    // The faces smooth into each other may be nets: they are read as the rounds they are.
    let mut near: BTreeSet<FaceId> = BTreeSet::new();
    let mut nets: BTreeSet<FaceId> = BTreeSet::new();
    for &m in moved {
        for u in body.face(m).ok_or_else(|| absent(m.into()))?.uses() {
            pay(budget, cx.stop)?;
            for n in u.edge().fins() {
                pay(budget, cx.stop)?;
                match body.face(n.face).map(scx_brep::Face::surface) {
                    Some(Surface::Cylinder(_) | Surface::Torus(_)) => {
                        near.insert(n.face);
                    }
                    Some(Surface::Nurbs(_)) => {
                        near.insert(n.face);
                        nets.insert(n.face);
                    }
                    _ => {}
                }
            }
        }
    }
    if near.is_empty() {
        return Ok(None);
    }
    for &r in &near {
        for u in body.face(r).into_iter().flat_map(scx_brep::Face::uses) {
            pay(budget, cx.stop)?;
            for n in u.edge().fins() {
                pay(budget, cx.stop)?;
                let s = body.face(n.face).map(scx_brep::Face::surface);
                if matches!(s, Some(Surface::Nurbs(_))) {
                    nets.insert(n.face);
                }
            }
        }
    }
    let read = if nets.is_empty() {
        None
    } else {
        with_rounds(body, &nets, cx.doc, cx.settings.proofs, budget, cx.stop).map_err(
            |e| match e {
                BooleanError::Cancelled => LocalError::Stopped,
                e => LocalError::Boolean(e),
            },
        )?
    };
    let own = body;
    let body = read.as_ref().unwrap_or(own);
    let mut found: Vec<Hollow> = Vec::new();
    for &m in moved {
        hollows(body, m, moved, t, &mut found, budget, cx)?;
    }
    if found.is_empty() {
        return Ok(None);
    }
    let rounds: BTreeSet<FaceId> = found.iter().map(|x| x.1).collect();
    let torn = || {
        LocalError::from(MoveRefusal::TouchesBlend {
            faces: rounds.iter().copied().collect(),
        })
    };
    if read.is_some() && !cx.promotes() {
        return Err(torn());
    }
    let mut with: BTreeMap<FaceId, Surface> = BTreeMap::new();
    let mut walls: BTreeMap<EdgeId, Opening> = BTreeMap::new();
    let put = |f: FaceId, by: Vec3| -> Result<Surface, LocalError> {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        Ok(face.surface().transformed(&Affine::translation(by))?.0)
    };
    // the rounds of the other corners
    if let Some(foot) = foot::foot(body, moved, t, budget, cx)? {
        for &r in foot.rounds.difference(&rounds) {
            pay(budget, cx.stop)?;
            let Some(foot::Goes::By(by)) = foot.slid.as_ref().map(|s| &s.by) else {
                return Err(torn());
            };
            with.insert(r, put(r, *by)?);
        }
    }
    for (m, r, d, s) in &found {
        pay(budget, cx.stop)?;
        if !s.free(body, *m, |g| moved.contains(&g)) {
            return Err(torn());
        }
        // The round it runs into stays, so nothing that round rests on may be moved.
        for u in body
            .face(s.far())
            .into_iter()
            .flat_map(scx_brep::Face::uses)
        {
            Meter::new(budget, cx.stop).spend(edge_look(u.edge()))?;
            if u.edge().fins().any(|n| moved.contains(&n.face)) {
                return Err(torn());
            }
        }
        let size = s.radius();
        let made = s.rolled(body, (*m, *d), size, None).map_err(|_| torn())?;
        // one round between two moved flats has two places
        if with.insert(*r, made.surface).is_some() {
            return Err(torn());
        }
        walls.extend(made.walls);
    }
    for &m in moved {
        pay(budget, cx.stop)?;
        with.insert(m, put(m, t)?);
    }
    let with: Vec<(FaceId, Surface)> = with.into_iter().collect();
    let new = (
        BTreeMap::new(),
        Vec::new(),
        BTreeMap::new(),
        BTreeMap::new(),
    );
    let given = (BTreeMap::new(), BTreeMap::new());
    let how = (Offsetting::Faces, walls);
    let done = super::step(
        budget,
        cx,
        |cx| replace_faces_walled(body, &with, given, new, BTreeMap::new(), how, cx),
        |done| done.report.work,
    )?;
    Ok(Some(done.kind()))
}

/// Puts in `found` each hollow round beside the flat `m` that runs into another.
fn hollows(
    body: &Brep,
    m: FaceId,
    moved: &BTreeSet<FaceId>,
    t: Vec3,
    found: &mut Vec<Hollow>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(), LocalError> {
    let face = body.face(m).ok_or_else(|| absent(m.into()))?;
    let (Surface::Plane(p), Some(out)) = (face.surface(), out_side(body, m)?) else {
        return Ok(());
    };
    let d = (p.frame().z().as_vec() * out).dot(t);
    let mut walked: BTreeSet<FaceId> = BTreeSet::new();
    let mut asked: BTreeSet<(FaceId, FaceId)> = BTreeSet::new();
    for u in face.uses() {
        Meter::new(budget, cx.stop).spend(edge_look(u.edge()))?;
        for r in u.edge().fins().map(|n| n.face) {
            let Some(round) = body.face(r).filter(|_| !moved.contains(&r)) else {
                continue;
            };
            if !matches!(round.surface(), Surface::Cylinder(_) | Surface::Torus(_)) {
                continue;
            }
            // one walk round it, however many edges it shares with the flat
            if !walked.insert(r) {
                continue;
            }
            for v in round.uses() {
                Meter::new(budget, cx.stop).spend(edge_look(v.edge()))?;
                for far in v.edge().fins().map(|n| n.face) {
                    if far == r || moved.contains(&far) || !asked.insert((r, far)) {
                        continue;
                    }
                    let s = met(body, r, far, &mut Meter::new(budget, cx.stop))?;
                    if let Some(s) = s.filter(|s| s.rests_on(face) == Some(true)) {
                        found.push((m, r, d, s));
                    }
                }
            }
        }
    }
    Ok(())
}
