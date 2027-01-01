// Written for solidcorex. Apache-2.0.
//! Where the direct move of a wall is parted, because it goes in past more than one fold of a roof or a floor beside
//! it (row `PF11566`, issue #2613).
//!
//! The wall ends at the roof, and past a fold at the roof's next face. Past several folds in one go the direct move
//! could leave what stands between them: a lip past the wall that nothing of the body asks for. The face offset takes
//! its raw offset along there ([`again`](super::again)). It refuses some of these moves that the direct one has right,
//! so the whole move is not handed to it.
//!
//! [`parted`] also makes the move in stages where two corners were joined into one ([`Planar::Parts`](super::Planar::Parts)).
//!
//! **So** each stage passes one place where the wall comes to a corner. It ends between that one and
//! the next, and the rest is made on the body it leaves, where the wall ends at the next roof face. Every stage is a
//! face offset.
//!
//! **The places** are read off the body as given: the corners the wall's plane comes to as it climbs the
//! edges that start at it. Corners at one height are one place, as where a fold runs along the wall.
//! Where two places lie less than [`APART`] zones apart no stage can end between them, and the whole move is left to one
//! go. The move may end closer than that past the last of them, as the last stage starts well before it: past
//! the second place or a later one, and by more than one zone. A place that the wall ends within a zone of is not passed.
//!
//! **Bodies of planes alone.** A round hole anywhere in the body, and the move is left to one go, folds or not.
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
use scx_brep::{Brep, Edge, FaceId, Vertex, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;

use super::stages::APART;
use super::{BETWEEN, In, SAME_DIR, inputs_paid, read, topology};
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
/// [`OffsetError::Exhausted`], each face and each edge of the body charged, and each corner come to its edges, before
/// they are read; [`OffsetError::Stopped`]. Both come before any answer about the body.
pub(crate) fn first(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, OffsetError> {
    let tol = body.resolution().zone().mm();
    let Some(ins) = inputs_paid(body, asks, budget, stop)? else {
        return Ok(None);
    };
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
        for u in f.uses() {
            read(budget, 1, stop)?;
            open.push(u.start().id());
        }
    }
    let mut seen: BTreeSet<VertexId> = open.iter().copied().collect();
    let mut places: Vec<Place> = Vec::new();
    let mut passed: Vec<VertexId> = Vec::new();
    while let Some(v) = open.pop().and_then(|v| body.vertex(v)) {
        let here = height(v.point().to_vec());
        let mut ends = Vec::new();
        for e in v.edges() {
            read(budget, 1, stop)?;
            let far = other_end(v, e);
            ends.push((far.id(), height(far.point().to_vec())));
        }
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
    if places.windows(2).any(close) {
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
/// [`OffsetError::Exhausted`], each edge at a corner charged, and each that one is held against; [`OffsetError::Stopped`].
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
    // The faces found to stand beside the wall.
    let mut beside: BTreeSet<FaceId> = BTreeSet::new();
    for v in passed.iter().filter_map(|&v| body.vertex(v)) {
        let at = v.point();
        // The two faces of each edge here.
        let mut edges: Vec<[FaceId; 2]> = Vec::new();
        // The edges here of each face, and the way each goes. perf: an edge is held against those of its two faces alone,
        // not against all that meet at the tip of a fan.
        let mut of: BTreeMap<FaceId, Vec<(usize, Vec3)>> = BTreeMap::new();
        for e in v.edges() {
            read(budget, 1, stop)?;
            let mut fins = e.fins().map(|x| x.face);
            // Every edge has two faces ([`inputs_paid`]).
            let (Some(a), Some(b)) = (fins.next(), fins.next()) else {
                continue;
            };
            let to = other_end(v, e).point() - at;
            for f in [a, b] {
                of.entry(f).or_default().push((edges.len(), to));
            }
            edges.push([a, b]);
        }
        for (i, &[a, b]) in edges.iter().enumerate() {
            for (tread, riser) in [(a, b), (b, a)] {
                let (Some(t), Some(r)) = (planes.get(&tread), planes.get(&riser)) else {
                    continue;
                };
                if beside.contains(&tread) || t.n.dot(me.n) <= core::f64::consts::FRAC_1_SQRT_2 {
                    continue;
                }
                // The two go in at their edge, seen from where the wall goes: another edge of either here
                // stands before the other.
                let mut goes_in = false;
                for (f, n) in [(tread, r.n), (riser, t.n)] {
                    for &(j, to) in of.get(&f).into_iter().flatten() {
                        read(budget, 1, stop)?;
                        goes_in |= j != i && n.dot(to) * me.d < -tol * me.d.abs();
                    }
                }
                if !goes_in {
                    continue;
                }
                // The wall's own neighbour is no tread: the wall goes along it.
                let Some(face) = body.face(tread) else {
                    continue;
                };
                let mut stands = true;
                for u in face.uses() {
                    read(budget, 1, stop)?;
                    stands &= !u.edge().fins().any(|x| moves(x.face));
                }
                if stands {
                    return Ok(true);
                }
                beside.insert(tread);
            }
        }
    }
    Ok(false)
}

/// The end of `e` that is not `v`.
fn other_end<'a>(v: Vertex<'a>, e: Edge<'a>) -> Vertex<'a> {
    if e.start().id() == v.id() {
        e.end()
    } else {
        e.start()
    }
}

/// `made`, an operation on the body that `before` left, and `before`, as one. What `made` used up is not carried
/// along: [`parted`] reads it off the whole move at the end.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], each entry of both histories charged before it is read, and each thing the two reports
/// say; [`OffsetError::Stopped`].
pub(crate) fn composed<K>(
    before: Done<K>,
    mut made: Done<K>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Done<K>, OffsetError> {
    made.report.closed.clear();
    for r in [&before.report, &made.report] {
        read(
            budget,
            r.warnings.len() + r.skipped.len() + r.raised.len(),
            stop,
        )?;
    }
    let pay = |n| read(budget, n, stop);
    let changes = before
        .changes
        .then_by(made.changes, &made.body, |o| o, pay)?;
    Ok(Done::new(
        made.body,
        changes,
        before.report.then(made.report),
    ))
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
            Some(before) => composed(before, made, budget, cx.stop)?,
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

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
    use core::f64::consts::TAU;

    use scx_brep::op::PlainCx;
    use scx_brep::{Document, Face};
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::vector3d::Point3;

    use super::*;

    /// A frustum of `n` sides, radius 10 at z = 10 and 19.2 at 6.32, under a flat fan of `n` faces up to (0, 0, 11), and
    /// the first of its sides. That one goes in past its two upper corners and then the tip, where `n` edges meet.
    fn fan(n: usize) -> (Brep, FaceId) {
        let ring = |r: f64, z: f64| {
            (0..n).map(move |i| {
                let (sin, cos) = fmath::sin_cos(TAU * i as f64 / n as f64);
                Point3::new(r * cos, r * sin, z)
            })
        };
        let tip = Point3::new(0.0, 0.0, 11.0);
        let corners: Vec<Point3> = ring(10.0, 10.0)
            .chain(ring(19.2, 6.32))
            .chain([tip])
            .collect();
        let next = |i: usize| (i + 1) % n;
        let mut rings: Vec<Vec<usize>> = (0..n)
            .map(|i| vec![i, n + i, n + next(i), next(i)])
            .collect();
        rings.extend((0..n).map(|i| vec![i, next(i), 2 * n]));
        rings.push((n..2 * n).rev().collect());
        let made = scx_make::polyhedron(
            &corners,
            &rings,
            &mut PlainCx::new().cx(&Document::default()),
        );
        let made = made.unwrap();
        (made.body, made.faces.faces[0])
    }

    fn by(face: FaceId, d: f64) -> [(FaceId, Length); 1] {
        [(face, Length::from_mm(d))]
    }

    /// What the reading of a fan costs grows with its sides, not with their square, and what it says it cost holds each
    /// edge that another was held against.
    #[test]
    fn a_fan_is_read_at_a_cost_that_grows_with_its_sides() {
        let cost = |n: usize| {
            let (body, side) = fan(n);
            let mut budget = Budget::unlimited();
            let at = first(&body, &by(side, -3.2), &mut budget, &Stop::new());
            assert!(at.unwrap().is_some(), "{n} sides");
            budget.used()
        };
        let costs = [32, 64, 128, 256].map(cost);
        for w in costs.windows(2) {
            // twice the sides: a square would be four times the cost
            assert!(4 * w[1] < 9 * w[0], "{costs:?}");
        }
    }

    /// Without a grant one thing is read at most, and none once the stop is set, whatever the body is: a prism of 512
    /// sides, which has no fold, and a cylinder, which is no body of planes.
    #[test]
    fn nothing_is_read_without_a_grant_or_past_a_stop() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let (r, h) = (Length::from_mm(4.0), Length::from_mm(10.0));
        let round = scx_make::cylinder(&Frame::WORLD, r, h, &mut plain.cx(&doc)).unwrap();
        for body in [fan(512).0, round.body] {
            for f in body.faces().map(Face::id).take(3) {
                let mut none = Budget::new(0);
                let got = first(&body, &by(f, -1.0), &mut none, &Stop::new());
                assert!(matches!(got, Err(OffsetError::Exhausted)), "{got:?}");
                let stop = Stop::new();
                stop.set();
                let mut all = Budget::unlimited();
                let got = first(&body, &by(f, -1.0), &mut all, &stop);
                assert!(matches!(got, Err(OffsetError::Stopped)), "{got:?}");
                assert_eq!(all.used(), 0);
            }
        }
    }

    /// Every grant short of the whole cost ends as that, never as an answer about the folds.
    #[test]
    fn a_short_grant_is_no_answer() {
        let (body, side) = fan(8);
        let on = |limit: u64| {
            let mut budget = Budget::new(limit);
            first(&body, &by(side, -3.2), &mut budget, &Stop::new()).map(|at| (at, budget.used()))
        };
        let (at, cost) = on(u64::MAX).unwrap();
        assert!(at.is_some());
        for limit in 0..cost {
            assert!(
                matches!(on(limit), Err(OffsetError::Exhausted)),
                "{limit} of {cost}"
            );
        }
        assert_eq!(on(cost).unwrap(), (at, cost));
    }

    /// Two stages made one: the histories and reports that [`Done::then`] makes, at a cost that is charged, and nothing
    /// where the grant is short or the stop is set.
    #[test]
    fn composing_two_stages_is_paid_for() {
        let (body, side) = fan(8);
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let one = offset_faces_by(&body, &by(side, -0.2), Join::Extend, cx).unwrap();
        let two = offset_faces_by(&one.body, &by(side, -0.3), Join::Extend, cx).unwrap();
        let on = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            composed(one.clone(), two.clone(), &mut budget, stop).map(|d| (d, budget.used()))
        };
        let go = Stop::new();
        let (done, cost) = on(u64::MAX, &go).unwrap();
        let free = one.clone().then(two.clone());
        assert_eq!(done.changes, free.changes);
        assert_eq!(done.report, free.report);
        assert!(cost > 0);
        for limit in 0..cost {
            assert!(
                matches!(on(limit, &go), Err(OffsetError::Exhausted)),
                "{limit} of {cost}"
            );
        }
        assert!(on(cost, &go).is_ok());
        let stop = Stop::new();
        stop.set();
        assert!(matches!(on(u64::MAX, &stop), Err(OffsetError::Stopped)));
    }
}
