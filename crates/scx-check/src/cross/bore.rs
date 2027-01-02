// Written for solidcorex. Apache-2.0.
//! A cylinder section just reaching a planar rim (#2385).
//!
//! Start at O on the plane, proved outside its trimmed region. The segment to
//! any point F in the region meets a trim Q, possibly on a straight join in uv.
//! If Q is within g of a real edge point E and every such E is at least L from O,
//! then |F-E| <= |F-O| - L + 2g. For a section point P with plane foot F,
//! |P-E| <= |P-O| + 2|P-F| - L + 2g. One face bounds the crossing score.
//! No assertion about separation or about contact between shells follows.

use scx_brep::{EdgeShape, Face, Use, UseGeom, UvSide};
use scx_curve::{Circle, Curve, Curve2};
use scx_num::{
    budget::{Budget, Stop},
    certified::gamma,
    extent2d::Extent2d,
    extent3d::Extent3d,
    frame::Sense,
    interval::Ivl as I,
    vector3d::Vec3,
};
use scx_surface::{Cylinder, Plane, Surface};

use super::{Item, Target, ruling, seam};

type V = Vec3<I>;

/// Circle relative to the plane origin, as constant, cosine and sine terms.
fn terms(c: &Circle, plane: &Plane) -> [V; 3] {
    let f = c.frame();
    let r = I::from(c.radius().mm());
    [
        f.origin().map(I::from) - plane.frame().origin().map(I::from),
        f.x().as_vec().map(I::from) * r,
        f.y().as_vec().map(I::from) * (r * I::from(c.sense().sign())),
    ]
}

/// Length of x cos t + y sin t. The squared diagonal terms give a convex
/// combination and |2 cos t sin t| <= 1, even for a frame stored out of square.
fn radii(x: V, y: V) -> I {
    let skew = x.dot(y).mag();
    (x.norm_squared().hull(y.norm_squared()) + I::new(-skew, skew)).sqrt()
}

fn axes(p: &Plane) -> [V; 2] {
    [p.frame().x(), p.frame().y()].map(|v| v.as_vec().map(I::from))
}

/// Bound both the section as scored (including projection and the branch
/// claim) and the actual cylinder in this plane. For every in-plane vector
/// w, |w x z| >= |w| |n.z| for the plane's unit normal n.
fn reach(p: &Plane, c: &Cylinder, circle: &Circle, claim: f64, o: V) -> Option<I> {
    let [x, y] = axes(p);
    let [d, a, b] = terms(circle, p);
    let off = |v: V| (v - x * v.dot(x) - y * v.dot(y)).norm();
    // The two rounded projections as in Plane::foot_over. Each dot error
    // is at most gamma(8) times the vector length times the axis length.
    // Lifting the error multiplies by that axis length once more.
    let size = d.norm() + a.norm() + b.norm();
    let round = I::from(gamma(8)) * size * (x.norm_squared() + y.norm_squared());
    let gap = off(d) + off(a) + off(b) + round;
    let scored = (d - o).norm() + radii(a, b) + I::from(2.) * gap + I::from(claim);
    let z = c.frame().z().as_vec().map(I::from);
    let rate = x.cross(y).unit()?.dot(z).mig();
    if rate <= 0. || !rate.is_finite() {
        return None;
    }
    let base = c.frame().origin().map(I::from) - p.frame().origin().map(I::from);
    let actual = (ruling::radial_width(c)? + (base - o).cross(z).norm()) / I::from(rate);
    (actual.is_finite() && scored.is_finite()).then(|| actual.hull(scored))
}

/// The lift gap over the entire arc, measured even when no residual was
/// recorded. Both curves use the same parameter, in either loop sense.
fn arc(p: &Plane, u: Use<'_>, o: V) -> Option<(I, I)> {
    let EdgeShape::Curve {
        curve: Curve::Circle(c),
        interval: span,
    } = u.edge().shape()
    else {
        return None;
    };
    let UseGeom::Pcurve {
        curve: Curve2::Circle(pc),
        interval,
    } = u.geom()
    else {
        return None;
    };
    if interval.min() < span.min()
        || interval.max() > span.max()
        || u.edge().fins().len() > 2
        || seam(u.edge(), u.face())
    {
        return None;
    }
    let [x, y] = axes(p);
    let [d, a, b] = terms(c, p);
    let f = pc.frame();
    let lift = |s, t| x * I::from(s) + y * I::from(t);
    let r = I::from(pc.radius().mm());
    let delta = d - lift(f.origin().x, f.origin().y);
    let da = a - lift(f.x().x, f.x().y) * r;
    let db = b - lift(f.y().x, f.y().y) * (r * I::from(pc.sense().sign()));
    let gap = delta.norm() + da.norm() + db.norm();
    let lower = radii(a, b) - (d - o).norm();
    Some((lower, gap))
}

fn end(p: &Plane, u: Use<'_>, last: bool) -> Option<V> {
    let UseGeom::Pcurve {
        curve: Curve2::Circle(pc),
        interval,
    } = u.geom()
    else {
        return None;
    };
    let t = if last == (u.sense() == Sense::Forward) {
        interval.max()
    } else {
        interval.min()
    };
    let uv = pc.point_over(I::from(t));
    let [x, y] = axes(p);
    Some(x * uv.x + y * uv.y)
}

/// Only a single closed-form section, after the usual uv test. Bound the
/// whole circle even if the intersector stopped it at the chart's cut.
pub(super) fn at_rim(
    [a, b]: [Face<'_>; 2],
    items: &[Item<'_>],
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let [it] = items else { return None };
    let (Curve::Circle(circle), Target::Both, None) = (it.curve, it.target, it.branch) else {
        return None;
    };
    let (face, p, c) = match (a.surface(), b.surface()) {
        (Surface::Cylinder(c), Surface::Plane(p)) => (b, p, c),
        (Surface::Plane(p), Surface::Cylinder(c)) => (a, p, c),
        _ => return None,
    };
    let mut pay = |units| {
        stop.check().ok()?;
        budget.charge(units).ok()
    };
    pay(1)?;
    let centre = Extent3d::from_point(circle.frame().origin())?;
    let [u, v] = p.foot_over(&centre, 0.);
    let cell = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?;
    let [x, y] = axes(p);
    let o = x * u + y * v;
    let upper = reach(p, c, circle, it.claim, o)?;
    if !allowed.is_finite() || !(0.0..=allowed).contains(&it.claim) {
        return None;
    }
    for lp in face.loops() {
        pay(1)?;
        for (one, next) in lp.uses().zip(lp.uses().cycle().skip(1)) {
            pay(1)?;
            let (lower, gap) = arc(p, one, o)?;
            // The whole connector lifts to a segment. Charge its full
            // length to the preceding arc's end, including at loop closure.
            let join = (end(p, one, true)? - end(p, next, false)?).norm();
            let depth = upper - lower + I::from(2.) * (gap + join);
            if !depth.is_finite() || depth.hi > allowed {
                return None;
            }
        }
    }
    face.read_region_within(budget, stop).ok()?;
    if face.record().is_bounded_region() != Some(true) {
        return None;
    }
    let side = face
        .side_of_cell_by(cell, |n| {
            stop.check().map_err(|_| ())?;
            budget.charge(n).map_err(|_| ())
        })
        .ok()?;
    (side == Some(UvSide::Outside)).then_some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Finding, faces_cross_pairs, faces_touch_pairs};
    use scx_brep::{Brep, Document, FaceId, compound};
    use scx_num::{frame::Frame, units::Length, vector3d::Point3};
    use scx_testkit::bodies::made::{cylinder, torus_seat};

    // The smaller rim radius is 11. The cylinder of radius 7 reaches it
    // from inside the hole at an offset of 4. The wall spans the rim plane.
    fn seat(offset: f64, reversed: bool, frame: Frame) -> (Brep, FaceId, FaceId, Curve) {
        let doc = Document::default();
        let mm = Length::from_mm;
        let ring = torus_seat(&frame, mm(9.), [mm(2.), mm(3.)], &doc).unwrap();
        let centre = frame.origin() + *frame.x() * offset;
        let start = if reversed { -*frame.x() } else { *frame.y() };
        let axis = *frame.z();
        let f = Frame::new(centre - axis * 2., axis, start).unwrap();
        let rod = cylinder(&f, mm(7.), mm(4.), &doc).unwrap();
        let mut parts = [&ring.body, &rod.body];
        if reversed {
            parts.reverse();
        }
        let (body, maps) = compound(&parts, &doc).unwrap();
        let i = usize::from(reversed);
        let rim = maps[i].face(ring.faces.outer_rim).unwrap();
        let wall = maps[1 - i].face(rod.faces.wall).unwrap();
        let on = Frame::new(centre, axis, start).unwrap();
        let circle = Circle::new(on, mm(7.), Sense::Forward).unwrap();
        (body, wall, rim, Curve::Circle(circle))
    }

    #[test]
    fn only_a_shallow_section_passes_and_a_touch_is_still_asked() {
        let stop = Stop::new();
        for reversed in [false, true] {
            for shift in [-0.00002, 0., 0.00002] {
                let (body, wall, rim, section) = seat(4. + shift, reversed, Frame::WORLD);
                let mut faces = [wall, rim].map(|id| body.face(id).unwrap());
                if reversed {
                    faces.reverse();
                }
                let it = Item::on(&section, 0., core::f64::consts::TAU);
                let mut work = Budget::unlimited();
                let ok = at_rim(faces, &[it], 1e-5, &mut work, &stop);
                assert_eq!(ok.is_some(), shift <= 0.);
                let mut budget = Budget::unlimited();
                let (found, open) =
                    faces_cross_pairs(&body, &[(wall, rim)], &mut budget, &stop).unwrap();
                assert!(open.is_empty(), "{open:?}");
                if shift > 0. {
                    assert!(
                        matches!(&found[..], [Finding::FacesCross { depth, allowed, .. }] if depth.lower() > allowed.mm())
                    );
                } else {
                    assert!(found.is_empty());
                }
                if shift == 0. {
                    // Before the proof both orders exceeded 11,000 units.
                    assert!(budget.used() < 1_000, "{}", budget.used());
                    let (touch, open) =
                        faces_touch_pairs(&body, &[(wall, rim)], &mut Budget::unlimited(), &stop)
                            .unwrap();
                    assert!(open.is_empty(), "{open:?}");
                    assert!(
                        matches!(&touch[..], [Finding::ShellsTouch { .. }]),
                        "{touch:?} {open:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn the_whole_proof_must_fit_and_a_claim_can_consume_the_margin() {
        let frame =
            Frame::new(Point3::new(17., -43., 29.), Vec3::new(3., 4., 5.), Vec3::X).unwrap();
        let (body, wall, rim, section) = seat(4., false, frame);
        let faces = [wall, rim].map(|id| body.face(id).unwrap());
        let it = Item::on(&section, 0., core::f64::consts::TAU);
        let stop = Stop::new();
        let ask = |items: &[Item<'_>], budget: &mut Budget| {
            ruling::scan(budget, &stop, |share| {
                at_rim(faces, items, 1e-5, share, &stop)
            })
        };
        let mut paid = Budget::unlimited();
        assert!(ask(&[it], &mut paid).unwrap());
        assert!(paid.used() > 0);
        assert!(ask(&[it], &mut Budget::new(paid.used())).unwrap());
        assert!(matches!(
            ask(&[it], &mut Budget::new(paid.used() - 1)),
            Err(super::super::Halt::Exhausted)
        ));
        assert!(!ask(&[Item { claim: 1e-5, ..it }], &mut paid).unwrap());
        assert!(!ask(&[it, it], &mut paid).unwrap());
        stop.set();
        let mut fresh = Budget::unlimited();
        assert!(matches!(
            ask(&[it], &mut fresh),
            Err(super::super::Halt::Cancelled)
        ));
        assert_eq!(fresh.used(), 0);
    }

    #[test]
    fn the_centre_must_be_outside_and_the_stored_wall_must_fit_too() {
        let (body, wall, rim, section) = seat(4., false, Frame::WORLD);
        let mm = Length::from_mm;
        let disc = cylinder(&Frame::WORLD, mm(12.), mm(2.), &Document::default()).unwrap();
        let passes = |wall, face| {
            let item = Item::on(&section, 0., core::f64::consts::TAU);
            at_rim(
                [wall, face],
                &[item],
                1e-5,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .is_some()
        };
        let wall = body.face(wall).unwrap();
        let rim = body.face(rim).unwrap();
        assert!(passes(wall, rim));
        // The same outer circle, but the plane now fills the hole.
        assert!(!passes(wall, disc.body.face(disc.faces.bottom).unwrap()));
        // Supply the old circle for a wall that has moved past the rim.
        // A bound on the offered curve alone would still pass.
        let (moved, id, ..) = seat(4.00002, false, Frame::WORLD);
        assert!(!passes(moved.face(id).unwrap(), rim));
    }

    #[test]
    fn every_arc_and_the_join_back_to_the_first_count() {
        use scx_num::{
            cert::{Basis, Recorded},
            units::Accuracy,
        };
        use std::sync::Arc;
        let (body, wall, rim, section) = seat(4., false, Frame::WORLD);
        let edge = body.face(rim).unwrap().record().loops[1].uses[0].edge;
        let it = Item::on(&section, 0., core::f64::consts::TAU);
        for gap in [0., 3e-6] {
            let mut draft = body.clone().into_draft();
            draft.split_edge(edge, 1.25).unwrap();
            let inner = &mut draft.face_mut(rim).unwrap().loops[1];
            assert_eq!(inner.uses.len(), 2);
            if gap > 0. {
                // Twice the measured lift alone fits. The connector to
                // the other arc spends the rest of the allowance.
                let last = &mut inner.uses[1];
                let UseGeom::Pcurve {
                    curve: Curve2::Circle(pc),
                    ..
                } = &mut last.geom
                else {
                    panic!("circular trim")
                };
                *pc = scx_curve::Circle2::new(
                    *pc.frame(),
                    Length::from_mm(pc.radius().mm() + gap),
                    pc.sense(),
                )
                .unwrap();
                last.bound = Some(Arc::new(Recorded {
                    acc: Accuracy::new(Length::from_mm(gap * 1.01)).unwrap(),
                    basis: Basis::Measured,
                }));
            }
            let (changed, _) = draft.finish(&Document::default()).unwrap();
            let faces = [wall, rim].map(|id| changed.face(id).unwrap());
            let got = at_rim(faces, &[it], 1e-5, &mut Budget::unlimited(), &Stop::new());
            assert_eq!(got.is_some(), gap == 0.);
        }
    }
}
