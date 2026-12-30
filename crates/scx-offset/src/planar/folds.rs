// Written for solidcorex. Apache-2.0.
//! Where the direct move of a wall is parted, because it goes in past more than one fold of a roof or a floor beside
//! it (row `PF11636`, issue #2613).
//!
//! The wall ends at the roof, and past a fold at the roof's next face. Past several folds in one go the direct move
//! could leave what stands between them: a lip past the wall that nothing of the body asks for. The face offset takes
//! its raw offset along there ([`again`](super::again)). It refuses some of these moves that the direct one has right,
//! so the whole move is not handed to it.
//!
//! **So** each stage passes one place where the wall comes to a corner. It ends between that one and
//! the next, and the rest is made on the body it leaves, where the wall ends at the next roof face. Every stage is a
//! face offset.
//!
//! **The places** are read off the body as given: the corners the wall's plane comes to as it climbs the
//! edges that start at it. Corners at one height are one place, as where a fold runs along the wall.
//! Where two places lie less than [`APART`] zones apart no stage can end between them, and the whole move is left to one
//! go. So is one that ends as close past a place.
//!
//! **Treads.** A face that looks the way the wall does, behind a corner that goes in, is no fold: a top that rises past
//! the one beside it, or sinks past it, leaves it standing. Such a move is left to one go, folds or not.
//!
//! **Outwards.** Where the wall draws a face beside it out, the roof may run on over its own folds, as a face pushed
//! past the end of the one beside it does. Such a move is left to one go.
//!
//! **Folds along the wall.** Two of them, one after the other, are left to one go. There the roof beside the wall runs
//! on to it at its own slope, past one fold as past several, or the wall leaves the folds behind whole.
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;

use super::stages::APART;
use super::{BETWEEN, In, SAME_DIR, inputs, read, topology};
use crate::between::{share, still};
use crate::error::OffsetError;
use crate::join::{Join, Offset, counted, offset_faces_by, settled};

/// Where the wall comes to a corner, or to several at once.
#[derive(Clone, Copy)]
struct Place {
    /// How far the wall has gone there.
    at: f64,
    /// Whether an edge starts there that lies along the wall.
    along: bool,
}

/// The part of the move `asks` to make first, where a wall of a body of planes passes more than one place on
/// its way; `None` where it passes at most one or a tread, where it draws a face beside it out, where two lie too close
/// together, where the faces that move do not lie on one plane, and where the distance is not finite.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], each corner come to charged its edges; [`OffsetError::Stopped`].
pub(crate) fn first(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, OffsetError> {
    let tol = body.resolution().zone().mm();
    let Some(ins) = inputs(body, asks) else {
        return Ok(None);
    };
    read(budget, ins.len(), stop)?;
    let mut goes = ins.iter().filter(|i| i.d != 0.0);
    let Some(me) = goes.next() else {
        return Ok(None);
    };
    let one = |i: &In| {
        (i.n - me.n).max_dimension() <= SAME_DIR
            && (i.h - me.h).abs() <= tol
            && (i.d - me.d).abs() <= tol
    };
    if !goes.all(one) {
        return Ok(None);
    }
    let (way, far) = (me.n * me.d.signum(), me.d.abs());
    // No stage is the last one there. The offset refuses such a distance by name.
    if !far.is_finite() {
        return Ok(None);
    }
    let from = me.h * me.d.signum();
    let height = |p: Vec3| way.dot(p) - from;
    let wall: BTreeSet<FaceId> = ins.iter().filter(|i| i.d != 0.0).map(|i| i.id).collect();
    let mut open: Vec<VertexId> = Vec::new();
    for f in wall.iter().filter_map(|&f| body.face(f)) {
        read(budget, f.uses().count(), stop)?;
        open.extend(f.uses().map(|u| u.start().id()));
    }
    let mut seen: BTreeSet<VertexId> = open.iter().copied().collect();
    let mut places: Vec<Place> = Vec::new();
    let mut passed: Vec<VertexId> = Vec::new();
    while let Some(v) = open.pop().and_then(|v| body.vertex(v)) {
        read(budget, v.edges().count(), stop)?;
        let here = height(v.point().to_vec());
        let ends = v.edges().map(|e| {
            let far = if e.start().id() == v.id() {
                e.end()
            } else {
                e.start()
            };
            (far.id(), height(far.point().to_vec()))
        });
        let ends: Vec<_> = ends.collect();
        for &(next, there) in &ends {
            if there > tol && there >= here - tol && there < far - tol && seen.insert(next) {
                open.push(next);
            }
        }
        if here <= tol {
            // An edge that runs back from the wall: the faces at it grow as the wall goes.
            if ends.iter().any(|e| e.1 < -tol) {
                return Ok(None);
            }
            continue;
        }
        passed.push(v.id());
        places.push(Place {
            at: here,
            along: ends.iter().any(|e| (e.1 - here).abs() <= tol),
        });
    }
    places.sort_by(|a, b| a.at.total_cmp(&b.at));
    let places: Vec<Place> = places
        .chunk_by(|a, b| b.at - a.at <= tol)
        .filter_map(|p| {
            Some(Place {
                at: p.last()?.at,
                along: p.iter().any(|p| p.along),
            })
        })
        .collect();
    let close = |w: &[Place]| match w {
        [a, b] => !(a.along && b.along) && b.at - a.at < APART * tol,
        _ => false,
    };
    let end = places.last().map_or(far, |p| far - p.at);
    if end < APART * tol || places.windows(2).any(close) {
        return Ok(None);
    }
    let two = places.windows(2).find_map(|w| match w {
        [a, b] if !(a.along && b.along) => Some((a.at, b.at)),
        _ => None,
    });
    let Some((end, start)) = two else {
        return Ok(None);
    };
    if passes_a_tread(body, &ins, me, &passed, budget, stop)? {
        return Ok(None);
    }
    Ok(Some((end + (start - end) * BETWEEN) / far))
}

/// Whether the wall `me` passes a tread at one of the corners `passed`: a face that looks more the way the wall does
/// than across it, behind a corner that goes in. The wall leaves it standing and goes on beside it, over
/// its own place alone.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], each corner charged its edges twice; [`OffsetError::Stopped`].
fn passes_a_tread(
    body: &Brep,
    ins: &[In],
    me: &In,
    passed: &[VertexId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let tol = body.resolution().zone().mm();
    read(budget, ins.len(), stop)?;
    let planes: BTreeMap<FaceId, &In> = ins.iter().map(|i| (i.id, i)).collect();
    let moves = |f: FaceId| planes.get(&f).is_some_and(|i| i.d != 0.0);
    for v in passed.iter().filter_map(|&v| body.vertex(v)) {
        read(budget, 2 * v.edges().count(), stop)?;
        let at = v.point();
        // Each edge here, the way it goes and its two faces.
        let edges: Vec<(Vec3, Vec<FaceId>)> = v
            .edges()
            .map(|e| {
                let far = if e.start().id() == v.id() {
                    e.end()
                } else {
                    e.start()
                };
                (far.point() - at, e.fins().map(|x| x.face).collect())
            })
            .collect();
        for (i, (_, on)) in edges.iter().enumerate() {
            for (&tread, &riser) in on.iter().zip(on.iter().rev()) {
                let (Some(t), Some(r)) = (planes.get(&tread), planes.get(&riser)) else {
                    continue;
                };
                if t.n.dot(me.n) <= core::f64::consts::FRAC_1_SQRT_2 {
                    continue;
                }
                // The two go in at their edge, seen from where the wall goes: another edge of either here
                // stands before the other.
                let mut others = edges.iter().enumerate().filter(|(j, _)| *j != i);
                if !others.any(|(_, (to, of))| {
                    let before = |f: FaceId, n: Vec3| {
                        of.contains(&f) && n.dot(*to) * me.d < -tol * me.d.abs()
                    };
                    before(tread, r.n) || before(riser, t.n)
                }) {
                    continue;
                }
                // The wall's own neighbour is no tread: the wall goes along it.
                let Some(face) = body.face(tread) else {
                    continue;
                };
                read(budget, face.uses().count(), stop)?;
                if !face.uses().any(|u| u.edge().fins().any(|x| moves(x.face))) {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// The move `asks` in stages, the first as far as its part `at` ([`first`]). Each passes one place, as an offset of
/// its own.
///
/// perf: one more offset, with its gate, for each place past the first.
///
/// # Errors
///
/// The first stage's own; [`TopologyChanges`](crate::error::OffsetUnsupported::TopologyChanges) where a later one is
/// refused, as that names faces the caller does not have; a defect as it is;
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
pub(crate) fn parted(
    body: &Brep,
    asks: &[(FaceId, Length)],
    at: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let mut done: Option<Done<Offset>> = None;
    let (mut left, mut at) = (asks.to_vec(), Some(at));
    // Every stage passes a corner of the body for good.
    for _ in 0..=body.vertices().len() {
        let from = done.as_ref().map_or(body, |d| &d.body);
        let part = at.unwrap_or(1.0);
        let now = share(&left, part);
        let stage = |cx: &mut Cx<'_>| offset_faces_by(from, &now, Join::Extend, cx);
        let made = counted(budget, cx, stage, |d| Some(&d.report))?;
        let made = made.map_err(|e| {
            let foreign = done.is_some() && e.declines() && !matches!(e, OffsetError::NoSolid);
            if foreign { topology(asks) } else { e }
        })?;
        let mut goes = None;
        if at.is_some() {
            let kept = made
                .changes
                .faces
                .kept_index(|n| read(budget, n, cx.stop))?;
            let rest = still(from, &made, &kept, &left, part, budget, cx.stop)?;
            goes = Some(rest.ok_or_else(|| topology(asks))?);
        }
        let mut all = match done {
            Some(before) => before.then(made),
            None => made,
        };
        let Some(rest) = goes.filter(|r| !r.is_empty()) else {
            // How far the move had gone where a face was used up is counted from its start.
            all.report.closed = crate::used_up::closures(body, asks, &all, budget, cx.stop)?;
            return settled(all, budget);
        };
        at = first(&all.body, &rest, budget, cx.stop)?;
        (left, done) = (rest, Some(all));
    }
    Err(topology(asks))
}
