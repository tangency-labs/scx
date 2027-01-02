// Written for solidcorex. Apache-2.0.
//! The chamfer at the mouth of a hole in a blend's end face, met by the blend's end (row PF14096).
//!
//! A round or chamfer of an upright edge ends on the top of a plate. A hole beside it with a chamfered
//! mouth comes nearer to the blend at the top than further down: the blend can run over the chamfer and
//! stay clear of the hole. It opens nothing then. The chamfer's own cone ends on the blend instead of on
//! the top for a stretch, and every face goes on being what it was. The crease trim builds that.
//!
//! **What counts as such a strip** ([`alone`]) is read from the faces and edges alone, not from how they
//! were made:
//! - the face meets one of the plan's end faces, and every edge between the two is convex, or every one
//!   is smooth (a rounded mouth);
//! - it lies at a mouth in the end face ([`at_mouth`]): on a loop of it that no support of the blend is on,
//!   or where a side bites into the mouth, between two stretches of one support. The flat beyond a rounded
//!   top edge meets the round as a rounded mouth's strip does, but stands between the blend's two supports;
//! - it has edges to faces that do not meet that end face, and all of these are convex too; where it starts
//!   smoothly they may be smooth as well. So the walls behind it turn away from the blend. A pocket's
//!   wall, which meets the floor in a concave edge or a round, is no strip. Its edges to faces that do
//!   meet the end face are not asked: the corners of a square hole's four chamfers, or the plate's side
//!   where that was moved in over the chamfer;
//! - none of its edges is at another end face: a plain hole's wall runs from one end face to the other,
//!   and a blend that reaches it opens the hole all along;
//! - the blend touches none of the faces past it. The wall behind a strip starts at the far end face as a
//!   strip does at its own, and is told apart by that.
//!
//! The crease trim asks it of every face its round touches that is none of its own, on the body cut. A
//! blend that reaches the hole's wall behind a strip is refused as before.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::budget::{Budget, Exhausted, Stop};

use crate::crease::SMOOTH;
use crate::{InsertError, Plan};

/// A unit paid and the stop asked, before a step of a walk here.
fn spend(budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    #[cfg(test)]
    tests::sets_the_stop(stop);
    crate::insert::spend(budget, stop)
}

/// Whether all of `crossed`, and there is one at least, are strips at a mouth in an end face of `plan`
/// (module docs). What cannot be read is no strip.
///
/// perf: only where a blend's end meets a face that is not its own: a unit for each edge at the plan's
/// corners, each of those faces, each edge round them and round the faces beside them, two for each round
/// their end face, and a convexity proof for each of the edges round those faces that it needs.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub(crate) fn alone(
    body: &Brep,
    plan: &Plan,
    crossed: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    if crossed.is_empty() {
        return Ok(false);
    }
    let (mut ends, mut supports) = (BTreeSet::new(), BTreeSet::new());
    for c in plan.corners() {
        for (edges, faces) in [(c.others(), &mut ends), (c.blended(), &mut supports)] {
            for &e in edges {
                spend(budget, stop)?;
                let fins = body.edge(e).into_iter().flat_map(scx_brep::Edge::fins);
                faces.extend(fins.map(|u| u.face));
            }
        }
    }
    ends.retain(|f| !supports.contains(f));
    let mut met = BTreeSet::new();
    for &f in crossed {
        spend(budget, stop)?;
        met.insert(f);
    }
    for &f in crossed {
        if !strip(body, f, (&ends, &supports), &met, budget, stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether the face `f` is a strip at a mouth in one of `ends` ([`alone`]).
fn strip(
    body: &Brep,
    f: FaceId,
    (ends, supports): (&BTreeSet<FaceId>, &BTreeSet<FaceId>),
    crossed: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    if ends.contains(&f) || supports.contains(&f) {
        return Ok(false);
    }
    let rims = rims(body, f, budget, stop)?;
    let mut at = rims.iter().filter(|(_, g)| ends.contains(g));
    let Some(&(_, end)) = at.next() else {
        return Ok(false);
    };
    if at.any(|&(_, g)| g != end) {
        return Ok(false);
    }
    if !at_mouth(body, f, (end, supports), budget, stop)? {
        return Ok(false);
    }
    let mut smooth = None;
    for &(e, _) in rims.iter().filter(|r| r.1 == end) {
        let Some(bend) = bend(body, e, budget, stop)? else {
            return Ok(false);
        };
        if *smooth.get_or_insert(bend == Bend::Smooth) != (bend == Bend::Smooth) {
            return Ok(false);
        }
    }
    let mut behind = false;
    // whether each face past it meets the end face too
    let mut beside = BTreeMap::new();
    for &(e, g) in rims.iter().filter(|r| r.1 != end) {
        let at_end = match beside.entry(g) {
            Entry::Occupied(known) => *known.get(),
            Entry::Vacant(new) => {
                let theirs = self::rims(body, g, budget, stop)?;
                *new.insert(theirs.iter().any(|r| r.1 == end))
            }
        };
        if at_end {
            continue;
        }
        if crossed.contains(&g) {
            return Ok(false);
        }
        behind = true;
        match bend(body, e, budget, stop)? {
            Some(Bend::Convex) => {}
            Some(Bend::Smooth) if smooth == Some(true) => {}
            _ => return Ok(false),
        }
    }
    Ok(behind)
}

/// Whether `f` is at a mouth in the face `end` wherever it meets it: going round `end` from there, the first
/// of `supports` is the same one either way, or there is none.
fn at_mouth(
    body: &Brep,
    f: FaceId,
    (end, supports): (FaceId, &BTreeSet<FaceId>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    for lp in body.face(end).into_iter().flat_map(scx_brep::Face::loops) {
        // for each use in turn whether `f` is across it, and the support that is
        let mut round = Vec::new();
        for u in lp.uses() {
            spend(budget, stop)?;
            let mut met = (false, None);
            for g in u.edge().fins().map(|x| x.face) {
                met.0 |= g == f;
                met.1 = met.1.or_else(|| supports.get(&g).copied());
            }
            round.push(met);
        }
        let Some(first) = round.iter().position(|m| m.1.is_some()) else {
            continue;
        };
        let (mut last, mut between) = (None, false);
        let turned = round.iter().skip(first).chain(round.iter().take(first + 1));
        for &(at_f, support) in turned {
            spend(budget, stop)?;
            between |= at_f;
            if support.is_some() {
                if between && last != support {
                    return Ok(false);
                }
                (last, between) = (support, false);
            }
        }
    }
    Ok(true)
}

/// The edges of `f` shared with another face, each with that face.
fn rims(
    body: &Brep,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<(EdgeId, FaceId)>, InsertError> {
    let mut out = BTreeSet::new();
    for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
        spend(budget, stop)?;
        let others = u.edge().fins().map(|x| x.face).filter(|&g| g != f);
        out.extend(others.map(|g| (u.edge().id(), g)));
    }
    Ok(out)
}

/// How the faces meet at an edge, all along it.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Bend {
    Convex,
    Smooth,
}

/// How the faces meet at the edge `e`; `None` where they are not proved to meet in one of these ways all
/// along it.
fn bend(
    body: &Brep,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Bend>, InsertError> {
    match convex_along(body, e, SMOOTH, budget, stop) {
        Ok(ConvexAlong::Convex) => Ok(Some(Bend::Convex)),
        Ok(ConvexAlong::Tangent) => Ok(Some(Bend::Smooth)),
        Err(BodyqError::Exhausted { limit }) => Err(InsertError::Exhausted(Exhausted { limit })),
        Err(BodyqError::Cancelled) => Err(InsertError::Stopped),
        Ok(_) | Err(_) => Ok(None),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_planar::{Region, Segment};
    use scx_surface::Surface;
    use scx_surface::blend::Section;

    use super::*;
    use crate::past_opening::tests::{fail_after, fails_here, steps};

    /// The kind of step at which a test sets a call's stop: a payment here.
    const STOP: &str = "stop at a mouth";

    pub(super) fn sets_the_stop(stop: &Stop) {
        if fails_here(stop, STOP) {
            stop.set();
        }
    }

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn at(x: f64, y: f64, z: f64) -> Frame {
        Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::new(0.6, 0.8, 0.0)).unwrap()
    }

    /// The block `30 x 30 x 10` less round bars, each about `(25, 25)` with its radii below and above and
    /// its heights.
    fn block(bars: &[([f64; 2], [f64; 2])]) -> Brep {
        let (doc, mut cx) = (Document::default(), PlainCx::new());
        let size = [30.0, 30.0, 10.0].map(mm);
        let mut b = scx_make::block(&Frame::WORLD, size, &mut cx.cx(&doc))
            .unwrap()
            .body;
        for &(r, [lo, hi]) in bars {
            let bar = scx_make::cone(
                &at(25.0, 25.0, lo),
                r.map(mm),
                mm(hi - lo),
                &mut cx.cx(&doc),
            );
            let op = BooleanOp::Subtract;
            b = boolean(&b, &bar.unwrap().body, op, &mut cx.cx(&doc))
                .unwrap()
                .body;
        }
        b
    }

    /// The faces of `b` that lie about the bars' axis, by how high their middles stand, lowest first.
    fn round(b: &Brep) -> Vec<FaceId> {
        let mut all: Vec<(f64, FaceId)> = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_) | Surface::Cone(_)))
            .map(|f| (f.bounding_box().unwrap().mid().z, f.id()))
            .collect();
        all.sort_by(|a, b| a.0.total_cmp(&b.0));
        all.into_iter().map(|(_, f)| f).collect()
    }

    /// [`alone`] of `crossed` under a round of the edge at `(30, 30)`.
    fn read(
        b: &Brep,
        crossed: &[FaceId],
        limit: u64,
        stop: &Stop,
    ) -> (Result<bool, InsertError>, u64) {
        let corner = |p: Point3| (p.x - 30.0).abs() < 1e-9 && (p.y - 30.0).abs() < 1e-9;
        let upright = b.edges().find(|e| {
            let ends = e.ends().map(|v| b.vertex(v).unwrap().point());
            ends.into_iter().all(corner)
        });
        let ask = crate::BlendAsk {
            edges: vec![upright.unwrap().id()],
            size: crate::Size::Radius(mm(2.0)),
            section: Section::Circle,
        };
        let (mut free, go) = (Budget::unlimited(), Stop::new());
        let plan = crate::plan::plan(b, &[ask], mm(1e-7), &mut free, &go).unwrap();
        let mut budget = Budget::new(limit);
        let out = alone(b, &plan, crossed, &mut budget, stop);
        (out, budget.used())
    }

    fn strip_alone(b: &Brep, crossed: &[FaceId]) -> bool {
        read(b, crossed, u64::MAX, &Stop::new()).0.unwrap()
    }

    /// The chamfers of a hole's mouths are strips, one or both, over a through hole and a blind one. The
    /// hole's wall is none, with the strip or without, nor are a plain hole's, a pocket's or a step's.
    #[test]
    fn only_the_chamfers_at_a_holes_mouths_are_strips() {
        let hole = ([2.0, 2.0], [-1.0, 11.0]);
        let top = ([2.0, 4.0], [9.0, 11.0]);
        let low = ([4.0, 2.0], [-1.0, 1.0]);
        let one = block(&[hole, top]);
        let [wall, cone] = round(&one)[..] else {
            panic!("two faces");
        };
        assert!(strip_alone(&one, &[cone]));
        assert!(!strip_alone(&one, &[cone, wall]));
        assert!(!strip_alone(&one, &[wall, cone]));
        assert!(!strip_alone(&one, &[]));
        let both = block(&[hole, top, low]);
        let [under, wall, over] = round(&both)[..] else {
            panic!("three faces");
        };
        assert!(strip_alone(&both, &[under, over]));
        assert!(!strip_alone(&both, &[under, wall, over]));
        let blind = block(&[([2.0, 2.0], [4.0, 11.0]), top]);
        let [wall, cone] = round(&blind)[..] else {
            panic!("two faces");
        };
        assert!(strip_alone(&blind, &[cone]));
        assert!(!strip_alone(&blind, &[wall]));
        for plain in [
            block(&[hole]),
            block(&[([2.0, 2.0], [4.0, 11.0])]),
            block(&[hole, ([3.0, 3.0], [8.0, 11.0])]),
        ] {
            let upper = *round(&plain).last().unwrap();
            assert!(!strip_alone(&plain, &[upper]));
        }
    }

    /// The flat beyond a bevelled top edge meets the bevel, the blend's end face, in a convex edge, and all
    /// its other edges are convex: it is no strip, for it stands between the blend's two sides.
    #[test]
    fn the_flat_beyond_a_bevelled_top_edge_is_no_strip() {
        use scx_num::vector2d::Point2;
        let (doc, mut cx) = (Document::default(), PlainCx::new());
        // x and height: 30 x 10, the top edge at x = 30 cut off by 2
        let p = [
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, 8.0],
            [28.0, 10.0],
            [0.0, 10.0],
        ];
        let p = p.map(|[x, z]| Point2::new(x, z));
        let next = p.iter().cycle().skip(1);
        let sides = p.iter().zip(next).map(|(a, b)| Segment::line(*a, *b));
        let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
        let on = Frame::new(Point3::new(0.0, 30.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
        let span = scx_make::Span::new(mm(0.0), mm(30.0));
        let b = scx_make::extrude(&region, &on, span, &mut cx.cx(&doc))
            .unwrap()
            .body;
        let flat = b.faces().find(|f| {
            let over = f.bounding_box().unwrap();
            (over.mid().z - 10.0).abs() < 1e-3
        });
        assert!(!strip_alone(&b, &[flat.unwrap().id()]));
    }

    /// A grant of what it costs is enough, every smaller one is spent, and a stop is heard before the
    /// first step and at each one after.
    #[test]
    fn every_edge_read_is_paid_for() {
        let b = block(&[([2.0, 2.0], [-1.0, 11.0]), ([2.0, 4.0], [9.0, 11.0])]);
        let crossed = [round(&b)[1]];
        let go = Stop::new();
        let (out, full) = read(&b, &crossed, u64::MAX, &go);
        assert!(out.unwrap());
        assert!(read(&b, &crossed, full, &go).0.unwrap());
        for limit in 0..full {
            let (out, _) = read(&b, &crossed, limit, &go);
            assert!(matches!(out, Err(InsertError::Exhausted(_))), "{limit}");
        }
        let stop = Stop::new();
        stop.set();
        let (out, used) = read(&b, &crossed, full, &stop);
        assert!(matches!(out, Err(InsertError::Stopped)));
        assert_eq!(used, 0);
        let stop = Stop::new();
        let paid = steps(&stop, STOP, || {
            assert!(read(&b, &crossed, full, &stop).0.unwrap());
        });
        // the blend's corners, the cone's two edges, and the top's four twice and the mouth's rim
        assert!(paid > 20, "{paid}");
        let mut last = None;
        for k in 0..paid {
            let stop = Stop::new();
            let _stops = fail_after(&stop, (STOP, k));
            let (out, used) = read(&b, &crossed, full, &stop);
            assert!(matches!(out, Err(InsertError::Stopped)), "{k}");
            assert!(last < Some(used) && used < full, "{k}: {used}");
            last = Some(used);
        }
    }
}
