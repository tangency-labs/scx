// Written for solidcorex. Apache-2.0.
//! Tangent contacts through the whole Boolean (BO22, 75 §13.13): a line or circle where
//! the operands' faces touch with one normal and part again. Each case is judged against
//! its closed-form volume, in all four operations (the fourth with the operands swapped).
//!
//! The rule is D5's: a touch along a line or circle that ends on edges of the faces on
//! both sides is an edge of four fins, built and ordered by bend ([`crate::pinch`]). A
//! ruling that ends inside a face (short of its rims) where both sides of it are kept is
//! the same edge of four fins, the face slit along it (`BO31b`), except where a union's
//! crevice beside a cylinder lying along a plane is thinner than the resolution: it is
//! closed instead (PF2957); a whole circle inside a
//! face cuts it in two and is a circular edge of four fins with no slit. A point touch
//! inside a face is a point loop (BO25). Where the wall between a cavity and the outside is
//! thinner than the resolution beside a ruling, it is opened instead (PF2887). An
//! operation that keeps one side of the touch builds. The point touches of a sphere against
//! a cylinder or torus off its axis are in [`super::contacts`]'s point contacts.

use std::f64::consts::PI;

use scx_brep::{Brep, Document};

use super::contacts::{result, ring};
use super::cuboid;
use super::face_face::{X, Z, ball, cyl};
use super::whole::{INTERSECT, SUBTRACT, UNION, volume};
use crate::BooleanOp;

const Y: [f64; 3] = [0.0, 1.0, 0.0];

/// What one operation answers: a body of this volume (zero is empty) and the number of
/// edges of four fins on it. Since `BO31b` every case here builds; the refusal that remains
/// (a line too far off the face for an exact pcurve) is in `tests/ops_cases.rs`.
#[derive(Clone, Copy, Debug)]
struct Want {
    volume: f64,
    pinched: usize,
}

const fn built(volume: f64, pinched: usize) -> Want {
    Want { volume, pinched }
}

/// `a ∪ b`, `a − b`, `a ∩ b` and `b − a`, each as `want`.
fn case(name: &str, a: &Brep, b: &Brep, want: [Want; 4], doc: Document) {
    let ops: [(BooleanOp, bool); 4] = [
        (UNION, false),
        (SUBTRACT, false),
        (INTERSECT, false),
        (SUBTRACT, true),
    ];
    for ((which, swapped), w) in ops.into_iter().zip(want) {
        let (x, y) = if swapped { (b, a) } else { (a, b) };
        let tag = format!("{name} {which:?} swapped {swapped}");
        let Want { volume: v, pinched } = w;
        let body = result(x, y, which, doc);
        let fours = body.edges().filter(|e| e.fins().len() == 4).count();
        assert_eq!(fours, pinched, "{tag}: edges of four fins");
        if v == 0.0 {
            assert_eq!(body.faces().count(), 0, "{tag}: empty");
        } else {
            let got = volume(&body);
            assert!((got - v).abs() <= 1e-9 * v, "{tag}: {got} against {v}");
        }
    }
}

/// The box [0, 10]^3, and a z = 2 cylinder of length 6 along y.
fn box_and_cylinder_volumes() -> (f64, f64) {
    (1000.0, PI * 4.0 * 6.0)
}

#[test]
fn a_cylinder_lying_on_a_box_touches_its_top_along_a_ruling_inside_it() {
    // The ruling runs from y = 2 to 8 on the top face z = 10: its ends are on the
    // cylinder's cap rims but inside the top face. Beside it the crevice between the two
    // solids is thinner than the resolution, so the union closes it (PF2957; Brett's Q4-A
    // and sub-resolution ruling (a)): one manifold solid joined along the mouth's lines, the
    // crevice recorded `Closed`, its volume the summed one plus at most the bound. Before
    // PF2957 the top face was slit along the ruling, an edge of four fins (BO31b; the pin
    // builds two solids sharing nothing, docs/12 near-touch-union-two-lumps). The other
    // operations keep one side.
    let doc = Document::default();
    let (vb, vc) = box_and_cylinder_volumes();
    let bx = cuboid([0.0; 3], [10.0; 3], doc);
    let c = cyl([2.0, 5.0, 12.0], X, Y, 2.0, 6.0, doc);
    let want = [built(vb + vc, 0), built(vb, 0), built(0.0, 0), built(vc, 0)];
    case("cylinder on top", &bx, &c, want, doc);
    for (x, y) in [(&bx, &c), (&c, &bx)] {
        let joined = result(x, y, UNION, doc);
        assert_eq!(joined.regions().filter(|r| r.is_solid()).count(), 1);
        let removed = joined.removed();
        assert!(!removed.is_empty());
        assert!(
            removed
                .iter()
                .all(|r| r.how == scx_brep::op::Removal::Closed),
            "{removed:?}"
        );
        let bound: f64 = removed.iter().map(|r| r.bound).sum();
        // the volume is read to 1e-10 of itself, so 1e-9 of it either way
        let (got, v) = (volume(&joined), vb + vc);
        assert!(
            got >= v - 1e-9 * v && got <= v + bound + 1e-9 * v,
            "{got} against {v}, bound {bound}"
        );
    }
}

#[test]
fn a_cylinder_inside_a_box_touching_its_top_opens_its_mouth_as_a_cavity() {
    // The same ruling from inside: the box less the cylinder is a cavity meeting the outer
    // boundary along it. The wall between them is thinner than the resolution beside the
    // ruling, so it is opened (PF2887; Brett's sub-resolution ruling (a), (b)): a manifold
    // solid whose mouth closes on the cylinder's cap rims, one wall recorded `Opened`, its
    // volume within the bound (which the case's 1e-9 holds). Before PF2887 an edge of four
    // fins in the slit top face (`BO31b`, as the pin builds it).
    let doc = Document::default();
    let (vb, vc) = box_and_cylinder_volumes();
    let bx = cuboid([0.0; 3], [10.0; 3], doc);
    let c = cyl([2.0, 5.0, 8.0], X, Y, 2.0, 6.0, doc);
    let want = [built(vb, 0), built(vb - vc, 0), built(vc, 0), built(0.0, 0)];
    case("cylinder under top", &bx, &c, want, doc);
    let cut = result(&bx, &c, SUBTRACT, doc);
    let [r] = cut.removed() else {
        panic!("{:?}", cut.removed());
    };
    assert_eq!(r.how, scx_brep::op::Removal::Opened);
    let got = volume(&cut);
    assert!(
        (got - (vb - vc)).abs() <= r.bound,
        "{got} against {}",
        vb - vc
    );
}

#[test]
fn a_sphere_in_a_cylinder_of_its_radius_touches_the_wall_along_a_circle() {
    // The equator, a whole circle on the wall: the cylinder less the sphere is two pieces
    // meeting along it, an edge of four fins (the wall's two halves and the sphere's).
    let doc = Document::default();
    let cy = cyl([0.0, 0.0, -5.0], Z, X, 2.0, 10.0, doc);
    let s = ball([0.0; 3], 2.0, doc);
    let (vcy, vs) = (PI * 4.0 * 10.0, 4.0 / 3.0 * PI * 8.0);
    let want = [
        built(vcy, 0),
        built(vcy - vs, 1),
        built(vs, 0),
        built(0.0, 0),
    ];
    case("sphere in cylinder", &cy, &s, want, doc);
}

#[test]
fn parallel_cylinders_touching_along_a_whole_ruling_unite_at_one_edge() {
    // Equal and level, so the tangent ruling runs cap rim to cap rim on both; on the left
    // one it is the wall's seam, and either difference cuts and rejoins that wall there.
    let doc = Document::default();
    let v = PI * 4.0 * 10.0;
    let l = cyl([0.0; 3], Z, X, 2.0, 10.0, doc);
    let r = cyl([4.0, 0.0, 0.0], Z, X, 2.0, 10.0, doc);
    let want = [built(2.0 * v, 1), built(v, 0), built(0.0, 0), built(v, 0)];
    case("level cylinders", &l, &r, want, doc);
}

#[test]
fn parallel_cylinders_touching_along_part_of_a_ruling_unite_at_one_edge() {
    // Offset by 2.5 along the axis: the touch ends inside each wall, which the union slits
    // along it (BO31b), an edge of four fins; the other operations keep one side. The ruling is the left
    // wall's seam, so it reaches the right wall as an edge lying in it, not a section.
    let doc = Document::default();
    let v = PI * 4.0 * 10.0;
    let l = cyl([0.0; 3], Z, X, 2.0, 10.0, doc);
    let r = cyl([4.0, 0.0, 2.5], Z, X, 2.0, 10.0, doc);
    let want = [built(2.0 * v, 1), built(v, 0), built(0.0, 0), built(v, 0)];
    case("offset cylinders", &l, &r, want, doc);
}

#[test]
fn parallel_cylinders_touching_inside_both_walls_unite_at_one_edge() {
    // PF3056: offset by 2.5 along the axis, the seams a quarter turn off the ruling, so the
    // touch ends inside both walls and neither holds it as an edge: the union slits both
    // along it, one edge of four fins (before, neither was slit and the two solids touched
    // inside their faces). The other operations keep one side.
    let doc = Document::default();
    let v = PI * 4.0 * 10.0;
    let l = cyl([0.0; 3], Z, Y, 2.0, 10.0, doc);
    let r = cyl([4.0, 0.0, 2.5], Z, Y, 2.0, 10.0, doc);
    let want = [built(2.0 * v, 1), built(v, 0), built(0.0, 0), built(v, 0)];
    case("offset cylinders, seams off the ruling", &l, &r, want, doc);
    let joined = result(&r, &l, UNION, doc);
    assert_eq!(joined.edges().filter(|e| e.fins().len() == 4).count(), 1);
}

#[test]
fn a_cylinder_inside_a_bigger_one_touches_its_wall_from_within() {
    // r = 2 in r = 3, the axes 1 apart: the larger less the smaller is a wall meeting
    // itself along the ruling, bending apart (curvatures 1/3 and 1/2 on one side).
    let doc = Document::default();
    let (vbig, vc) = (PI * 9.0 * 10.0, PI * 4.0 * 6.0);
    let big = cyl([0.0; 3], Z, X, 3.0, 10.0, doc);
    let small = cyl([1.0, 0.0, 2.0], Z, X, 2.0, 6.0, doc);
    let want = [
        built(vbig, 0),
        built(vbig - vc, 1),
        built(vc, 0),
        built(0.0, 0),
    ];
    case("cylinder in cylinder", &big, &small, want, doc);
}

#[test]
fn a_ball_inside_a_box_touching_its_top_opens_a_mouth_there() {
    // A point touch inside the top face: the box less the ball thins the top to nothing
    // there, under the resolution, so since PF2787 the wall is opened, a mouth where the top
    // and the ball part by the zone, recorded as removed (it met itself there before, a point
    // loop on each face, BO25). No edge of four fins either way.
    let doc = Document::default();
    let bx = cuboid([0.0; 3], [10.0; 3], doc);
    let b = ball([5.0, 5.0, 7.0], 3.0, doc);
    let vb = 4.0 / 3.0 * PI * 27.0;
    let want = [
        built(1000.0, 0),
        built(1000.0 - vb, 0),
        built(vb, 0),
        built(0.0, 0),
    ];
    case("ball under top", &bx, &b, want, doc);
    let cut = result(&bx, &b, SUBTRACT, doc);
    assert_eq!(cut.removed().len(), 1, "ball under top: the mouth's record");
}

#[test]
fn a_torus_lying_on_a_box_touches_its_top_along_a_whole_circle_at_one_edge() {
    // R 4, r 1 about z, on the box's top z = -1: its lowest circle lies inside the top face.
    // A closed contact does not dangle: it cuts the top into a disc and a ring, so the
    // union keeps it as one circular edge of four fins without a slit (BO22's refusal is
    // for a contact that ends inside the face). The other operations keep one side: the
    // box, nothing, the torus (2 pi^2 R r^2).
    let doc = Document::default();
    let bx = cuboid([-10.0, -10.0, -10.0], [10.0, 10.0, -1.0], doc);
    let t = ring(4.0, 1.0, doc);
    let (vb, vt) = (20.0 * 20.0 * 9.0, 2.0 * PI * PI * 4.0);
    let want = [built(vb + vt, 1), built(vb, 0), built(0.0, 0), built(vt, 0)];
    case("torus on top", &bx, &t, want, doc);
}
