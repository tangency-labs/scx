// Written for solidcorex. Apache-2.0.
//! Flat faces offset beside rounds ([`Motion::Offset`]; #3891).
//!
//! An offset of flats that all go the same way is that translation. Where every round tangent to them stands in
//! an inside corner or is curved along an outside edge it goes with them as it does then ([`super::foot`],
//! [`super::s_foot`]). Any other offset would leave a round behind or tear it, and is refused by name: rounds on
//! straight outside edges alone, or flats that go different ways. A translation steps off a round on a straight
//! outside edge; an offset never does.
//!
//! A round stored as a net is read as the cylinder or torus it is, for the question alone, so a part and its
//! spline copy get one answer. So is a flat stored as a net of any degree, where rounds are looked for that an
//! offset would tear.

use std::collections::BTreeSet;

use scx_boolean::{BooleanError, with_rounds};
use scx_brep::op::Cx;
use scx_brep::{Brep, Face, FaceId};
use scx_num::budget::Budget;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::{RecognizeKinds, Surface, recognize_kinds};

use super::unread::pay;
use super::{foot, touches_blend};
use crate::error::LocalError;
use crate::notched_bevel::outward;
use crate::replace::absent;
use crate::runs_on::Meter;
use crate::s_joint::edge_look;

/// The one translation that offsets the flats `moved` by `d`, where a round beside them may go with them; `None`
/// where nothing curved is beside them and no piece of round is `parted` from them ([`foot::parted`]), they go
/// different ways, one is no flat, or the rounds of a patch of them on outside edges are all straight.
///
/// perf: a unit for each use of a moved face and each fin across it past the second; beside a net the whole body is read;
/// then the tangency of each edge between a flat and a curved face.
///
/// # Errors
///
/// The budget's end and a stop; a surface or a tangency that can't be read.
pub(super) fn one_way(
    body: &Brep,
    moved: &BTreeSet<FaceId>,
    d: Length,
    parted: bool,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec3>, LocalError> {
    let mut curved = parted;
    for &m in moved {
        for u in body.face(m).ok_or_else(|| absent(m.into()))?.uses() {
            Meter::new(budget, cx.stop).spend(edge_look(u.edge()))?;
            curved |= u.edge().fins().any(|n| {
                let s = body.face(n.face).map(Face::surface);
                !moved.contains(&n.face) && !matches!(s, Some(Surface::Plane(_)))
            });
        }
    }
    if !curved {
        return Ok(None);
    }
    let read = read_beside(body, moved, budget, cx)?;
    let at = read.as_ref().unwrap_or(body);
    let mut way: Option<Vec3> = None;
    for &m in moved {
        pay(budget, cx.stop)?;
        let Some((_, out)) = at.face(m).and_then(outward) else {
            return Ok(None);
        };
        let by = out * d.mm();
        // (one direction, to the rounding of its stored numbers)
        let alike = |v: Vec3| (v - by).length() <= 8.0 * f64::EPSILON * by.length();
        if !way.is_none_or(alike) {
            return Ok(None);
        }
        way = way.or(Some(by));
    }
    let torn = touches_blend(
        at,
        (moved, &BTreeSet::new(), &BTreeSet::new()),
        (&[], false),
        budget,
        cx,
    )?;
    let torn: BTreeSet<FaceId> = torn.into_iter().collect();
    let go = foot::all_go(at, moved, &torn, budget, cx)?;
    Ok(way.filter(|_| go))
}

/// The rounds an offset of the flats among `moved` would tear where one stands on a net, that read as the surface
/// it is; none where there is no net beside them.
///
/// # Errors
///
/// As [`one_way`].
pub(super) fn torn_on_nets(
    body: &Brep,
    moved: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<FaceId>, LocalError> {
    let nets = nets_beside(body, moved, budget, cx)?;
    let read = read_as_rounds(body, &nets, budget, cx)?;
    let at = read.as_ref().unwrap_or(body);
    // A flat face may be stored as a net of any degree and any number of points, which the reading leaves a net.
    let mut flat: BTreeSet<FaceId> = BTreeSet::new();
    for &f in &nets {
        pay(budget, cx.stop)?;
        if let Some(s @ Surface::Nurbs(net)) = at.face(f).map(Face::surface)
            && let accuracy = cx.doc.resolution().zone_accuracy()
            && let (over, kind) = (net.domain(), RecognizeKinds::Plane)
            && recognize_kinds(s, &over, accuracy, kind, budget, cx.stop)?.is_some()
        {
            flat.insert(f);
        }
    }
    if read.is_none() && flat.is_empty() {
        return Ok(Vec::new());
    }
    // (a round grown itself keeps its tangent walls)
    let round = |f: &FaceId| !flat.contains(f) && at.face(*f).and_then(outward).is_none();
    let still: BTreeSet<FaceId> = moved.iter().copied().filter(round).collect();
    touches_blend(at, (moved, &still, &flat), (&[], false), budget, cx)
}

/// `body` with its nets read as the surfaces they are, where one of `moved` or a face beside one is a net;
/// `None` where none is, or none is read.
fn read_beside(
    body: &Brep,
    moved: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Brep>, LocalError> {
    let nets = nets_beside(body, moved, budget, cx)?;
    read_as_rounds(body, &nets, budget, cx)
}

/// Those of `moved` and of the faces beside them that are nets.
fn nets_beside(
    body: &Brep,
    moved: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<BTreeSet<FaceId>, LocalError> {
    let mut nets: BTreeSet<FaceId> = BTreeSet::new();
    for &m in moved {
        for u in body.face(m).ok_or_else(|| absent(m.into()))?.uses() {
            Meter::new(budget, cx.stop).spend(edge_look(u.edge()))?;
            nets.extend(
                u.edge().fins().map(|n| n.face).filter(|&f| {
                    matches!(body.face(f).map(Face::surface), Some(Surface::Nurbs(_)))
                }),
            );
        }
    }
    Ok(nets)
}

/// `body` with its nets read as the surfaces they are, `nets` as rounds too; `None` where there are none, or
/// none is read.
fn read_as_rounds(
    body: &Brep,
    nets: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Brep>, LocalError> {
    if nets.is_empty() {
        return Ok(None);
    }
    with_rounds(body, nets, cx.doc, cx.settings.proofs, budget, cx.stop).map_err(|e| match e {
        BooleanError::Cancelled => LocalError::Stopped,
        e => LocalError::Boolean(e),
    })
}
