// Written for solidcorex. Apache-2.0.
//! The flat ends of a chamfer that lie in one plane (#4903): a pair of neighbours on one surface that is
//! not one face cut in two.
//!
//! A chamfer along half of the sharp edge between two tubes ends where the tubes turn tangent, in a flat
//! square to that edge at either tip. With both flats in one plane [`fuse_pair`](super::fuse_pair) has all it asks
//! for: a pair on one surface, and a new edge on each tube from flat to flat. But the plane is the one
//! the tubes' other common ellipse lies in, and the new edges are that ellipse. Joined, the flats take off
//! all that stands over the plane, a part of both tubes with the chamfer.
//!
//! [`takes_off_sides`] tells that pair by three things, all three together:
//!
//! - **A blend between them.** The deleted faces at both flats are nets or blend surfaces. A bar or a
//!   bead on a flat face, whose ends are flush with the sides, has flats, cylinders and the like there: it
//!   goes as a whole, and its ends with it.
//! - **The sides meet along the new edges.** Each new edge's middle is on the other side's surface too. The
//!   ends of a block, or the sides of a plate pointed at both ends, do not meet there.
//! - **The new edges run over the sides** as they stand ([`over_side`]). Over a slot or a recess they run
//!   through the gap, where the sides have nothing.
//!
//! What cannot be read is no such pair, and is joined as ever, but for a side whose outline is not
//! read: that counts as run over, as a face paired with itself does ([`on_own_face`](super::on_own_face)).

use std::collections::BTreeSet;

use scx_bodyq::BodyqError;
use scx_brep::FaceId;
use scx_curve::CurveError;
use scx_num::budget::Exhausted;
use scx_surface::Surface;

use super::{Run, Straight, gap_face, pay};
use crate::error::LocalError;
use crate::replace::{Work, absent};

/// Whether the `flats`' runs with the new edges of the `sides`, each with its run, are the ends of a
/// deleted blend between those sides, which the join would take off with it (module docs).
///
/// # Errors
///
/// A spent budget, the stop flag set, or a face the body does not hold.
pub(super) fn takes_off_sides(
    work: &mut Work<'_, '_>,
    gone: &BTreeSet<FaceId>,
    flats: [&Run; 2],
    sides: [(&Run, &Straight); 2],
) -> Result<bool, LocalError> {
    for b in flats.iter().flat_map(|r| &r.bounds) {
        pay(work, 1)?;
        let by = gap_face(work.body, gone, *b)?;
        if !matches!(
            work.surface_of(by)?,
            Surface::Nurbs(_) | Surface::Procedural(_)
        ) {
            return Ok(false);
        }
    }
    let [(r0, e0), (r1, e1)] = sides;
    for (e, other) in [(e0, r1), (e1, r0)] {
        pay(work, 1)?;
        let surface = work.surface_of(other.face)?.clone();
        match work.foot(&surface, e.0.point(e.1.mid())) {
            Ok((_, off)) if off <= work.tol => {}
            Ok(_) => return Ok(false),
            Err(e) if e.refused() => return Ok(false),
            Err(e) => return Err(e),
        }
    }
    Ok(over_side(work, r0, e0)? && over_side(work, r1, e1)?)
}

/// Whether the new edge `e` runs over the face of run `r`, read at its quarters and its middle: a hole there
/// is part of the face, and a cut from its rim does not hide all three.
fn over_side(work: &mut Work<'_, '_>, r: &Run, e: &Straight) -> Result<bool, LocalError> {
    let face = (work.body.face(r.face)).ok_or_else(|| absent(r.face.into()))?;
    let own = r.bounds.first().map(|b| b.lp);
    let loops = &face.record().loops;
    let holes: Vec<usize> = (1..loops.len()).filter(|&i| Some(i) != own).collect();
    for t in [0.5, 0.25, 0.75] {
        // the outline is enclosed afresh for each look where holes are left out of it
        for l in loops {
            pay(work, l.uses.len())?;
        }
        let p = e.0.point(e.1.evaluate(t));
        let (budget, stop) = (&mut *work.budget, work.stop);
        match scx_bodyq::face_contains_except(work.body, r.face, p, &holes, budget, stop) {
            Ok(false) => {}
            Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
            Err(BodyqError::Exhausted { limit }) => {
                return Err(CurveError::Exhausted(Exhausted { limit }).into());
            }
            Ok(true) | Err(_) => return Ok(true),
        }
    }
    Ok(false)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document};
    use scx_curve::CurveError;
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};

    use super::super::{Distances, bounds, cycles, planning, runs_of, straight};
    use super::*;
    use crate::error::LocalDefect;

    fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
        let doc = Document::default();
        boolean(a, b, op, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// A block standing on `z` of its foot's middle `o`.
    fn block(o: [f64; 3], z: Vec3, size: [f64; 3]) -> Brep {
        let y = Vec3::new(0.0, 1.0, 0.0);
        let f = Frame::new(Point3::new(o[0], o[1], o[2]), z, y).unwrap();
        let corner = f.to_world(Point3::new(-0.5 * size[0], -0.5 * size[1], 0.0));
        let f = Frame::new(corner, z, y).unwrap();
        let doc = Document::default();
        scx_make::block(&f, size.map(Length::from_mm), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    fn tube(o: [f64; 3], z: Vec3, [r, h]: [f64; 2]) -> Brep {
        let y = Vec3::new(0.0, 1.0, 0.0);
        let f = Frame::new(Point3::new(o[0], o[1], o[2]), z, y).unwrap();
        let (r, h) = (Length::from_mm(r), Length::from_mm(h));
        let doc = Document::default();
        scx_make::cylinder(&f, r, h, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// Two tubes of radius 10 mitred on `x + z = 0` and cut off flat on `z = x`, where they meet again; a bar
    /// 4 wide and 3 high across the flat, its ends flush with the tubes, and `holes` in the upright tube,
    /// away from it. The body and the bar's three faces.
    fn barred(holes: u32) -> (Brep, BTreeSet<FaceId>) {
        let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let big = [200.0, 200.0, 100.0];
        let up = tube([0.0, 0.0, -30.0], z, [10.0, 60.0]);
        let along = tube([-30.0, 0.0, 0.0], x, [10.0, 60.0]);
        let elbow = op(
            &op(&up, &block([0.0; 3], x + z, big), BooleanOp::Subtract),
            &op(&along, &block([0.0; 3], -(x + z), big), BooleanOp::Subtract),
            BooleanOp::Union,
        );
        let bar = op(
            &elbow,
            &block([0.5, 0.0, -0.5], z - x, [4.0, 200.0, 3.0 + 0.5_f64.sqrt()]),
            BooleanOp::Intersect,
        );
        let flat = op(&elbow, &block([0.0; 3], z - x, big), BooleanOp::Subtract);
        let mut body = op(&flat, &bar, BooleanOp::Union);
        for i in 0..holes {
            let at = [-12.0, 0.0, -14.0 - f64::from(i)];
            body = op(&body, &tube(at, x, [0.2, 4.0]), BooleanOp::Subtract);
        }
        let out = (z - x) * 0.5_f64.sqrt();
        let gone = (body.faces())
            .filter(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return false;
                };
                let (n, o) = (p.frame().z().as_vec(), p.frame().origin());
                n.y.abs() > 0.9 || (n.dot(out).abs() > 0.9 && (o - Point3::ORIGIN).dot(out) > 1.0)
            })
            .map(scx_brep::Face::id)
            .collect();
        (body, gone)
    }

    /// What [`takes_off_sides`] says of the bar's two flats, its faces nets where `nets`, and the work done.
    fn read(
        (body, gone): &(Brep, BTreeSet<FaceId>),
        nets: bool,
        limit: u64,
        stop: &Stop,
    ) -> (Result<bool, LocalError>, u64) {
        let of = (body.resolution(), body.resolution().xsect().mm());
        let (mut all, go) = (Budget::unlimited(), Stop::new());
        let plan = planning(body, of, &mut all, &go, Distances::Automatic);
        let runs = runs_of(&cycles(&bounds(&plan, gone).unwrap().0).unwrap()[0]).unwrap();
        assert_eq!(runs.len(), 4);
        let flat = |r: &Run| matches!(body.face(r.face).unwrap().surface(), Surface::Plane(_));
        let t = usize::from(!flat(&runs[0]));
        let run = |i: usize| &runs[(t + i) % 4];
        // the flat's own edge at the junction goes on over the gap to the next one
        let across = |from: &Run, to: &Run| {
            let at = body.vertex(from.junction).unwrap();
            let next = |e: &scx_brep::Edge<'_>| e.fins().all(|f| !gone.contains(&f.face));
            let e = at.edges().find(next).unwrap();
            let scx_brep::EdgeShape::Curve { curve, .. } = e.shape() else {
                panic!("{e:?}")
            };
            straight(&plan, e.id(), curve, from.junction, to.junction)
                .unwrap()
                .unwrap()
        };
        let (eb, ed) = (across(run(0), run(1)), across(run(2), run(3)));
        let mut budget = Budget::new(limit);
        let mut work = planning(body, of, &mut budget, stop, Distances::Automatic);
        if nets {
            let over = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
            for &f in gone {
                let net = body.face(f).unwrap().surface().to_nurbs(&over).unwrap();
                work.new.insert(f, Surface::Nurbs(net.into()));
            }
        }
        let sides = [(run(1), &eb), (run(3), &ed)];
        let out = takes_off_sides(&mut work, gone, [run(0), run(2)], sides);
        (out, budget.used())
    }

    /// The same two flats, sides and new edges: with a bar between them they are joined, with a blend
    /// they are its ends.
    #[test]
    fn a_bars_flats_are_one_face_and_a_blends_are_its_ends() {
        let barred = barred(0);
        assert_eq!(barred.1.len(), 3);
        let all = |nets| read(&barred, nets, u64::MAX, &Stop::new()).0.unwrap();
        assert!(!all(false));
        assert!(all(true));
    }

    /// Every grant short of the whole cost is spent and no answer, a stop is heard before anything is read,
    /// and a side with more loops costs more.
    #[test]
    fn the_look_is_paid_for_and_hears_a_stop() {
        let plain = barred(0);
        let (out, cost) = read(&plain, true, u64::MAX, &Stop::new());
        assert!(out.unwrap());
        for limit in 0..cost {
            let (out, _) = read(&plain, true, limit, &Stop::new());
            assert!(
                matches!(&out, Err(LocalError::Defect(LocalDefect::Curve(CurveError::Exhausted(x)))) if x.limit == limit),
                "{limit} of {cost}: {out:?}"
            );
        }
        let stop = Stop::new();
        stop.set();
        let (out, used) = read(&plain, true, u64::MAX, &stop);
        assert!(
            matches!(out, Err(LocalError::Stopped)) && used == 0,
            "{out:?}"
        );
        let (out, more) = read(&barred(10), true, u64::MAX, &Stop::new());
        assert!(out.unwrap());
        assert!(more >= cost + 10, "{more} against {cost}");
    }
}
