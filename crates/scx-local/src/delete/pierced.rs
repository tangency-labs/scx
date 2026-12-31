// Written for solidcorex. Apache-2.0.
//! A deleted wall whose rails are whole hole loops, pierced by a hole (a
//! bore a cross hole runs through). The sibling of [`super::mouths`], where the deleted face is
//! a rim round between a side and a plane.
//!
//! **The gap's cycles.** Each is either a *whole loop* of one neighbour, an inner loop whose
//! face, run on over it, covers it (the bore's rims on the top and the bottom), or a *mouth*:
//! one run of a neighbour's loop from a vertex round to it again, where the pierced hole's wall
//! comes out through the deleted face. The mouths come in one pair, on two faces of one surface
//! (the cross hole's wall on either side of the bore), each run standing between that face's
//! seam uses, the vertex it starts and ends at on the seam.
//!
//! **The closure.** Each whole loop is dropped: its face runs on over it. The hole's wall runs
//! on through the gap between its mouths: the first face's mouth gives way to the seam carried
//! across the gap, the second face's mouth edges, and the seam back. Those edges stay, shared by
//! the two faces, so the first face uses each against the way the second does, both read the way
//! out ([`Bound`]); the heal makes the two one face.
//!
//! **The reach** (`PT39`). The two faces of the hole's wall are one surface, so any split of the
//! gap between their mouths closes it, as a ring's two supports on one surface do
//! ([`crate::reach`]): where a face has a reach, the two together must cover the longest gap
//! along a ruling ([`longest_gap`]). The dropped loops grow nothing and meet any reach.
//!
//! **What is decided, not tried**, before the plan is touched. The cycles' kinds are read off the
//! gap. The two mouths are then shown to be the two ends of one tube:
//! - each goes once round the axis, by the change of `u` along its pcurves, which are
//!   continuous on the turn unrolled ([`round`]), and the two go opposite ways, read the way out;
//! - each stands between the two uses of its own face's seam, and both seams run along one
//!   ruling: every point of each, so both its ends, and in the order first seam, gap, second
//!   seam. The first face's whole seam becomes the line of that ruling.
//!
//! Anything else leaves the gap to the routes after this one.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeUse, FaceId, FaceRecord, UseGeom, VertexId};
use scx_curve::{Curve, Line};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Surface};

use super::{
    Bound, Ins, Plan, Reach, bound_use, gap_box, loop_cover, nth, on_axis, one_surface,
    out_reversed, span, whole_loop,
};
use crate::error::{LocalDefect, LocalError};
use crate::replace::{Work, absent};

/// A mouth: a run of one face's loop from a vertex on the face's seam round to it again.
struct Mouth {
    face: FaceId,
    lp: usize,
    /// The run, read the way out.
    run: Vec<Bound>,
    /// The vertex the run starts and ends at.
    at: VertexId,
    /// The seam, and its other end.
    seam: EdgeId,
    end: VertexId,
}

/// The cycle `c` as a mouth: one run of its face's loop, starting and ending at one vertex,
/// between the two uses of one edge along a ruling of the face's cylinder; `None` where it is
/// not.
fn mouth(work: &Work<'_, '_>, c: &[Bound]) -> Result<Option<Mouth>, LocalError> {
    let body = work.body;
    let b = *nth(c, 0)?;
    if !c.iter().all(|x| x.face == b.face && x.lp == b.lp) {
        return Ok(None);
    }
    let rec = body
        .face(b.face)
        .ok_or_else(|| absent(b.face.into()))?
        .record();
    let uses = &rec.loops.get(b.lp).ok_or(LocalDefect::Boundary)?.uses;
    let n = uses.len();
    let taken: BTreeSet<usize> = c.iter().map(|x| x.pos).collect();
    let starts: Vec<usize> = taken
        .iter()
        .copied()
        .filter(|p| !taken.contains(&((p + n - 1) % n)))
        .collect();
    // One run, in the loop's order from `start` to `last`.
    let [start] = starts[..] else {
        return Ok(None);
    };
    let last = (start + taken.len() - 1) % n;
    let (Some(before), Some(after)) = (uses.get((start + n - 1) % n), uses.get((last + 1) % n))
    else {
        return Ok(None);
    };
    if before.edge != after.edge || before.sense == after.sense {
        return Ok(None);
    }
    // The run read the way out, which is against the loop on a face with its material in front.
    let head = if out_reversed(body, b.face)? {
        last
    } else {
        start
    };
    let mut run = c.to_vec();
    run.rotate_left(c.iter().position(|x| x.pos == head).unwrap_or(0));
    let at = nth(&run, 0)?.from;
    if run.last().ok_or(LocalDefect::Boundary)?.to != at {
        return Ok(None);
    }
    let seam = body
        .edge(before.edge)
        .ok_or_else(|| absent(before.edge.into()))?;
    let end = match seam.ends() {
        [a, b] if a == at && b != at => b,
        [a, b] if b == at && a != at => a,
        _ => return Ok(None),
    };
    // Along a ruling: `u`, an arc's length round the cylinder, keeps still.
    for u in [before, after] {
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            return Ok(None);
        };
        let over = curve.enclose_over(interval.min(), interval.max());
        if span(over.x)?.length() > work.tol {
            return Ok(None);
        }
    }
    Ok(Some(Mouth {
        face: b.face,
        lp: b.lp,
        run,
        at,
        seam: before.edge,
        end,
    }))
}

/// Which way `run` goes round the axis of its face's wall, whose turn is `period`, read the way out:
/// `Some(1.0)` once with `u`, `Some(-1.0)` once against it, `None` where it does not go once
/// round. A use's pcurve is continuous on the turn unrolled, over the whole edge, so its ends'
/// `u` say how far the edge goes whatever its speed; the run is closed, so the sum is a whole
/// number of turns but for rounding.
pub(super) fn round(body: &Brep, run: &[Bound], period: f64) -> Result<Option<f64>, LocalError> {
    let mut along = 0.0;
    for b in run {
        let EdgeUse { geom, sense, .. } = bound_use(body, b)?;
        if let UseGeom::Pcurve { curve, interval } = geom {
            let d = curve.point(interval.max()).x - curve.point(interval.min()).x;
            along += if sense == Sense::Forward { d } else { -d };
        }
    }
    let turns = along / period;
    Ok(((turns.abs() - 1.0).abs() < 0.25).then(|| turns.signum()))
}

/// An upper bound, rounded outward, of the longest run of a ruling of `wall` between its mouths on the deleted
/// `faces`. Where they are one cylinder it is that cylinder's chord along the wall's axis,
/// longest on the ruling nearest its own axis (the wall's rulings stand off that axis by every
/// distance within the wall's radius of the two axes'). It is never more than the faces' box
/// along the axis, which alone bounds it over any other faces. Heights are read from a corner of
/// the faces' box, not from the wall's origin, which may lie so far along the axis that they
/// round away.
fn longest_gap(work: &Work<'_, '_>, faces: &[FaceId], wall: &Cylinder) -> Result<f64, LocalError> {
    let body = work.body;
    let exact = |v: Vec3| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
    let apart = |a: Point3, b: Point3| {
        Vec3::new(
            Ivl::from(a.x) - Ivl::from(b.x),
            Ivl::from(a.y) - Ivl::from(b.y),
            Ivl::from(a.z) - Ivl::from(b.z),
        )
    };
    let k = exact(wall.frame().z().as_vec());
    let mut base: Option<Vec3<Ivl>> = None;
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for &g in faces {
        for q in work.held.corners_over(&gap_box(body, work.held, g)?) {
            let from = *base.get_or_insert_with(|| q.map(|x| Ivl::from(x.mid())));
            let h = (q - from).dot(k);
            (lo, hi) = (lo.min(h.lo), hi.max(h.hi));
        }
    }
    let boxed = ((Ivl::from(hi) - Ivl::from(lo)) / k.norm()).hi;
    let first = *nth(faces, 0)?;
    for &g in faces {
        if g != first && !one_surface(work, first, g)? {
            return Ok(boxed);
        }
    }
    let Some(Surface::Cylinder(bore)) = body.face(first).map(scx_brep::Face::surface) else {
        return Ok(boxed);
    };
    let m = exact(bore.frame().z().as_vec());
    let n = k.cross(m);
    // The sine of the angle between the axes, whose directions have length 1 to rounding only.
    let long = n.norm();
    let sin = long / (k.norm() * m.norm());
    if !sin.is_positive() {
        return Ok(boxed);
    }
    let off = apart(wall.frame().origin(), bore.frame().origin()).dot(n) / long;
    let least = Ivl::from(off.mig()) - Ivl::from(wall.radius().mm());
    let (r, near) = (Ivl::from(bore.radius().mm()), Ivl::from(least.lo.max(0.0)));
    let square = (r * r - near * near).hi.max(0.0);
    let chord = (Ivl::from(2.0) * Ivl::from(square).sqrt() / sin).hi;
    Ok(if chord.is_finite() {
        chord.min(boxed)
    } else {
        boxed
    })
}

/// The closure of the [module](self), where the gap's `cycles` are its kinds; `None` where they
/// are not.
pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    reach: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
) -> Result<Option<Reach>, LocalError> {
    let body = work.body;
    let mut whole: Vec<Bound> = Vec::new();
    let mut mouths: Vec<&[Bound]> = Vec::new();
    for c in cycles {
        if whole_loop(body, c) {
            let b = *nth(c, 0)?;
            let rec = body
                .face(b.face)
                .ok_or_else(|| absent(b.face.into()))?
                .record();
            let lp = rec.loops.get(b.lp).ok_or(LocalDefect::Boundary)?;
            let alone = FaceRecord::new(rec.surface.clone(), rec.sides, vec![lp.clone()]);
            // Only a loop its face covers when run on over it (an inner loop).
            if alone.is_bounded_region() != Some(false) {
                return Ok(None);
            }
            whole.push(b);
        } else {
            mouths.push(c);
        }
    }
    let [c0, c1] = mouths[..] else {
        return Ok(None);
    };
    let (Some(m0), Some(m1)) = (mouth(work, c0)?, mouth(work, c1)?) else {
        return Ok(None);
    };
    if m0.face == m1.face || !one_surface(work, m0.face, m1.face)? {
        return Ok(None);
    }
    let surface = |f: FaceId| body.face(f).map(|f| f.surface().clone());
    let (Some(Surface::Cylinder(wall)), Some(Surface::Cylinder(other))) =
        (surface(m0.face), surface(m1.face))
    else {
        return Ok(None);
    };
    // Each mouth once round, and the two opposite ways about one axis: the ends of one tube.
    let [
        ParamDomain::Periodic { period: p0, .. },
        ParamDomain::Periodic { period: p1, .. },
    ] = [wall.domain().u, other.domain().u]
    else {
        return Ok(None);
    };
    let (Some(w0), Some(w1)) = (round(body, &m0.run, p0)?, round(body, &m1.run, p1)?) else {
        return Ok(None);
    };
    let flipped = on_axis(wall.frame(), other.frame()) == Some(true);
    if (w0 == w1) != flipped {
        return Ok(None);
    }
    // The two seams on one ruling, the gap between them: both ends of each.
    let point = |v: VertexId| {
        body.vertex(v)
            .map(scx_brep::Vertex::point)
            .ok_or_else(|| absent(v.into()))
    };
    let axis = wall.frame().z().as_vec();
    let on = [m0.end, m0.at, m1.at, m1.end];
    let mut heights = Vec::with_capacity(on.len());
    let foot = point(m0.end)?;
    for v in on {
        let d = point(v)? - foot;
        if d.cross(axis).length() > work.tol {
            return Ok(None);
        }
        heights.push(d.dot(axis));
    }
    if !(heights.is_sorted_by(|a, b| a < b) || heights.is_sorted_by(|a, b| a > b)) {
        return Ok(None);
    }
    let seam = m0.seam;
    let ends = body.edge(seam).ok_or_else(|| absent(seam.into()))?.ends();
    let [a, b] = ends.map(|v| point(if v == m0.at { m1.at } else { v }));
    let Ok(line) = Line::through(a?, b?) else {
        return Ok(None);
    };
    let interval = Extent1d::new(0.0, 1.0).ok_or(LocalDefect::Boundary)?;
    // The two faces' reaches, against the longest gap between their mouths. That holds for the
    // whole of the wall added, not only its edges: each point of it lies on a ruling between the
    // mouths, no longer than that gap, so within one face's reach of its mouth or within the
    // other's of the other.
    if reach.contains_key(&m0.face) || reach.contains_key(&m1.face) {
        let gap = longest_gap(work, faces, &wall)?;
        if !crate::reach::wall([m0.face, m1.face], gap, faces, reach, work.tol)? {
            return Ok(None);
        }
    }
    // The patch: the deleted faces, and each whole loop's cover.
    let mut patch: Option<Extent3d> = None;
    for &g in faces {
        let b = gap_box(body, work.held, g)?;
        patch = Some(patch.map_or(b, |p| p.union(b)));
    }
    for b in &whole {
        let rec = body
            .face(b.face)
            .ok_or_else(|| absent(b.face.into()))?
            .record();
        let lp = rec.loops.get(b.lp).ok_or(LocalDefect::Boundary)?;
        let cover = loop_cover(body, work.held, &rec.surface, lp)?;
        patch = Some(patch.map_or(cover, |p| p.union(cover)));
    }
    let Some(patch) = patch else {
        return Ok(None);
    };
    // The near face's seam runs on to the far mouth's seam vertex.
    for b in &whole {
        plan.drops.entry(b.face).or_default().insert(b.lp);
        plan.filled.insert((b.face, b.lp));
    }
    plan.spokes.insert(seam, (Curve::Line(line), interval));
    plan.merges.insert(m0.at, m1.at);
    // The far mouth in the near one's place: each edge against the far face's use of it.
    let mut list: Vec<(Ins, Sense)> = Vec::with_capacity(m1.run.len());
    for b in m1.run.iter().rev() {
        let edge = bound_use(body, b)?.edge;
        list.push((Ins::Old(edge), b.sense.reversed()));
        plan.kept.insert(edge);
    }
    plan.touched.insert(m0.face);
    let ed = plan.edits.entry((m0.face, m0.lp)).or_default();
    ed.out.extend(m0.run.iter().map(|b| b.pos));
    ed.new.entry(nth(&m0.run, 0)?.pos).or_default().extend(list);
    plan.fuse.push((m0.face, m1.face));
    Ok(Some(Reach::whole(patch)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;

    use super::*;
    use crate::delete::{Distances, planning};
    use crate::error::LocalRefusal;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    /// The gap a hole of radius 2 along x leaves in a bore of radius 4 is 8, and the longest run
    /// along x over the block's top as well is the block's 60, wherever along its axis the hole's
    /// origin lies: at 1e12, heights read from it are 1.2e-4 apart.
    #[test]
    fn the_longest_gap_does_not_hang_on_the_wall_s_origin() {
        let doc = Document::default();
        let mut own = PlainCx::new();
        let block = scx_make::block(&Frame::WORLD, [60.0, 40.0, 20.0].map(mm), &mut own.cx(&doc))
            .unwrap()
            .body;
        let at = Frame::new(Point3::new(30.0, 20.0, -1.0), Vec3::Z, Vec3::X).unwrap();
        let bore = scx_make::cylinder(&at, mm(4.0), mm(22.0), &mut own.cx(&doc))
            .unwrap()
            .body;
        let body = boolean(&block, &bore, BooleanOp::Subtract, &mut own.cx(&doc))
            .unwrap()
            .body;
        let with = |keep: &dyn Fn(&scx_brep::Face<'_, scx_brep::Finished>) -> bool| -> Vec<FaceId> {
            body.faces()
                .filter(|f| keep(f))
                .map(scx_brep::Face::id)
                .collect()
        };
        let round = with(&|f| matches!(f.surface(), Surface::Cylinder(_)));
        let mut wide = with(&|f| f.uses().all(|u| u.start().point().z > 19.0));
        assert_eq!(wide.len(), 1);
        wide.extend(&round);
        let res = doc.resolution();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let tol = res.xsect().mm();
        let work = planning(&body, (res, tol), &mut budget, &stop, Distances::Automatic);
        for d in [0.0, 1e3, 1e6, 1e9, 1e12, -1e12] {
            let at = Frame::new(Point3::new(d, 20.0, 10.0), Vec3::X, Vec3::Y).unwrap();
            let hole = Cylinder::new(at, mm(2.0), Sense::Forward).unwrap();
            let gap = longest_gap(&work, &round, &hole).unwrap();
            assert!((8.0..=8.0 + 1e-9).contains(&gap), "{d}: {gap}");
            let boxed = longest_gap(&work, &wide, &hole).unwrap();
            assert!((60.0..=60.0 + 1e-3).contains(&boxed), "{d}: {boxed}");
        }
    }

    /// Two reaches of 4 fall short of 8.00004 by twice the tolerance, and what is named
    /// covers it; of 8 rounded up they do not fall short. (Added to an origin at 1e12 and taken off
    /// again, 8.00004 is 8.)
    #[test]
    fn a_shortfall_past_the_tolerance_is_refused() {
        let doc = Document::default();
        let body = scx_make::block(&Frame::WORLD, [mm(1.0); 3], &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let ids: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
        let (f, g) = (*nth(&ids, 0).unwrap(), *nth(&ids, 1).unwrap());
        let tol = doc.resolution().xsect().mm();
        let read = |gap: f64, a: f64, b: f64| {
            let reach = BTreeMap::from([(f, mm(a)), (g, mm(b))]);
            crate::reach::wall([f, g], gap, &ids, &reach, tol)
        };
        let gap = 8.000_04;
        assert!(gap - 8.0 > tol);
        let Err(LocalError::Refused(LocalRefusal::Delete(
            crate::delete::DeleteRefusal::InsufficientReach { supports, .. },
        ))) = read(gap, 4.0, 4.0)
        else {
            panic!("two reaches of 4 pass {gap}");
        };
        let named: Vec<f64> = supports.iter().map(|s| s.sufficient.mm()).collect();
        assert!(named.iter().sum::<f64>() >= gap, "{named:?}");
        let (a, b) = (*nth(&named, 0).unwrap(), *nth(&named, 1).unwrap());
        assert!(matches!(read(gap, a, b), Ok(true)));
        assert!(matches!(read(8.0_f64.next_up(), 4.0, 4.0), Ok(true)));
    }
}
