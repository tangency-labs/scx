// Written for solidcorex. Apache-2.0.
//! Tangent contacts through the whole Boolean (BO22, 75 §13.13): a line or circle where
//! the operands' faces touch with one normal and part again. Each case is judged against
//! its closed-form volume, in all four operations (the fourth with the operands swapped).
//!
//! The rule is D5's: a touch along a line or circle that ends on edges of the faces on
//! both sides is an edge of four fins, built and ordered by bend ([`crate::pinch`]). A
//! ruling that ends inside a face (short of its rims) where both sides of it are kept is
//! the same edge of four fins, the face slit along it (`BO31b`), except where a union's
//! crevice beside a cylinder lying along a plane or a parallel cylinder is thinner than the
//! resolution and the two sides are joined elsewhere: it is closed instead (PF2957, PF2995;
//! free solids keep the edge, its line their sole link, PF3356, PF3404);
//! a whole circle inside a
//! face cuts it in two and is a circular edge of four fins with no slit. A point touch
//! inside a face is a point loop (BO25). Where the wall between a cavity and the outside is
//! thinner than the resolution beside a ruling, it is opened instead (PF2887). An
//! operation that keeps one side of the touch builds. The point touches of a sphere against
//! a cylinder or torus off its axis are in [`super::contacts`]'s point contacts.

use std::f64::consts::PI;

use scx_brep::{Brep, Document};
use scx_surface::Surface;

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
    // cylinder's cap rims but inside the top face. The cylinder lies free on the box, the
    // ruling the sole link between the two, so the union slits the top face along it: one
    // edge of four fins between two solids (D5, BO31b; PF3404 by PF3356's rule, where
    // PF2957 to PF3407 closed the crevice beside it into one solid). The pin builds two
    // solids sharing nothing, docs/12 near-touch-union-two-lumps. The other operations keep
    // one side.
    let doc = Document::default();
    let (vb, vc) = box_and_cylinder_volumes();
    let bx = cuboid([0.0; 3], [10.0; 3], doc);
    let c = cyl([2.0, 5.0, 12.0], X, Y, 2.0, 6.0, doc);
    let want = [built(vb + vc, 1), built(vb, 0), built(0.0, 0), built(vc, 0)];
    case("cylinder on top", &bx, &c, want, doc);
    for (x, y) in [(&bx, &c), (&c, &bx)] {
        let joined = result(x, y, UNION, doc);
        assert_eq!(joined.regions().filter(|r| r.is_solid()).count(), 2);
        assert_eq!(joined.edges().filter(|e| e.fins().len() == 4).count(), 1);
        assert!(joined.removed().is_empty(), "{:?}", joined.removed());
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

/// A cone from radius 4 to 1 over height 6 about `z`, and a radius-1 cylinder of length 3
/// lying on it along the ruling through `(0, 4, 0)`, from 1.5 along it: the cylinder's axis
/// stands 1 off the ruling along the cone's outward normal there, so the two are tangent
/// along a piece of the ruling that ends inside both walls (both seams are off it).
fn cylinder_on_a_cone_ruling(doc: Document) -> (Brep, Brep) {
    cylinder_by_a_cone_ruling(1.0, doc)
}

/// [`cylinder_on_a_cone_ruling`] with the cylinder's axis `off` along the cone's outward
/// normal from the ruling: `1` outside, `-1` inside the cone, both tangent along it.
fn cylinder_by_a_cone_ruling(off: f64, doc: Document) -> (Brep, Brep) {
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    let s5 = 5.0f64.sqrt();
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let radii = [Length::from_mm(4.0), Length::from_mm(1.0)];
    let cone = scx_testkit::bodies::made::cone(&f, radii, Length::from_mm(6.0), &doc)
        .unwrap()
        .body;
    // the ruling's direction and the cone's outward normal along it
    let (d, n) = ([0.0, -1.0 / s5, 2.0 / s5], [0.0, 2.0 / s5, 1.0 / s5]);
    let o = [0.0, 4.0 + 1.5 * d[1] + off * n[1], 1.5 * d[2] + off * n[2]];
    (cone, cyl(o, d, X, 1.0, 3.0, doc))
}

#[test]
fn a_cylinder_lying_on_a_cone_ruling_unites_at_one_edge() {
    // PF3335: the cylinder and the cone meet along their shared ruling's piece alone (each
    // lies on its own side of the cone's tangent plane there), so the union's volume is the
    // sum, 42 pi + 3 pi, and the contact is an edge of four fins, each wall slit along it as
    // PF3056 slits two cylinders'. Before, the pair's closed form called the ruling a
    // crossing, so no slit was made and the full check found the faces crossing on it. The
    // pin builds the union too (7 faces, valid).
    let doc = Document::default();
    let (vcone, vc) = (42.0 * PI, 3.0 * PI);
    let (cone, c) = cylinder_on_a_cone_ruling(doc);
    let want = [
        built(vcone + vc, 1),
        built(vcone, 0),
        built(0.0, 0),
        built(vc, 0),
    ];
    case("cylinder on a cone ruling", &cone, &c, want, doc);
    let want = [
        built(vcone + vc, 1),
        built(vc, 0),
        built(0.0, 0),
        built(vcone, 0),
    ];
    case("cone under a cylinder", &c, &cone, want, doc);
    for (x, y) in [(&cone, &c), (&c, &cone)] {
        let joined = result(x, y, UNION, doc);
        let mut scratch = scx_brep::op::Scratch::new();
        let (stop, settings) = (scx_num::budget::Stop::new(), scx_brep::op::Settings::new());
        let mut cx =
            scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
        let found = scx_check::check(&joined, &mut cx, scx_check::Scope::Full).unwrap();
        // Full clean (before PF3335: FacesCross on the ruling, the two shells meeting
        // inside both faces). The four-fin edge's radial order is decided by the faces'
        // sides of their shared tangent plane (`radial::sides`, PF3355): the cone lies on
        // its axis's side, the cylinder on the other, so each tied pair parts in order.
        assert!(found.list.is_empty(), "{found:?}");
        assert!(found.undecided.is_empty(), "{found:?}");
        assert!(joined.edges().any(|e| e.fins().len() == 4));
        assert_eq!(joined.regions().filter(|r| r.is_solid()).count(), 2);
    }
}

#[test]
fn a_cylinder_inside_a_cone_ruling_is_never_ordered_wrongly() {
    // PF3355, PF7645: the cylinder lies inside the cone along a ruling, so both faces are on the
    // axis's side of their shared tangent plane and part by their curvatures: whatever each
    // operation builds, the full check decides the radial order along the ruling and finds
    // none wrong.
    let doc = Document::default();
    let (cone, c) = cylinder_by_a_cone_ruling(-1.0, doc);
    for (x, y) in [(&cone, &c), (&c, &cone)] {
        for which in [UNION, SUBTRACT, INTERSECT] {
            let Ok(done) = super::whole::op(x, y, which, doc) else {
                continue;
            };
            let mut scratch = scx_brep::op::Scratch::new();
            let (stop, settings) = (scx_num::budget::Stop::new(), scx_brep::op::Settings::new());
            let mut cx =
                scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
            let found = scx_check::check(&done.body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(
                !found
                    .list
                    .iter()
                    .any(|f| matches!(f, scx_check::Finding::RadialOrder { .. })),
                "{which:?}: {found:?}"
            );
            assert!(
                !(found.undecided.iter())
                    .any(|u| matches!(u, scx_check::Undecided::RadialOrder { .. })),
                "{which:?}: {found:?}"
            );
        }
    }
}

/// The radius-1 rod of [`cylinder_on_a_cone_ruling`]'s cone, from `from` along the ruling for
/// `len`, its axis turned about the ruling by `w` (from the cone's outward normal towards
/// `x`), so it lies tangent along the ruling only at `w = 0`.
fn rod_turned_on_a_cone_ruling(from: f64, len: f64, w: f64, doc: Document) -> Brep {
    let s5 = 5.0f64.sqrt();
    let (d, n) = ([0.0, -1.0 / s5, 2.0 / s5], [0.0, 2.0 / s5, 1.0 / s5]);
    let (sw, cw) = (scx_num::fmath::sin(w), scx_num::fmath::cos(w));
    let side = [sw, n[1] * cw, n[2] * cw];
    let o = [side[0], 4.0 + from * d[1] + side[1], from * d[2] + side[2]];
    cyl(o, d, X, 1.0, len, doc)
}

#[test]
fn a_rod_turned_a_hair_about_a_cone_ruling_still_unites_at_one_edge() {
    // PF3390: turned by 3e-6 about the ruling the rod crosses the cone along the ruling and
    // along the rest of their quartic, which stands under the resolution (1e-5) off the ruling
    // inside both faces (the chord `2 w` over the summed curvatures, about 4e-6): the lens
    // between them is one place with the ruling, so the pair touches along it as at w = 0
    // (`a_cylinder_lying_on_a_cone_ruling_unites_at_one_edge`). Before, the closed form
    // called the ruling a crossing and left the rest to the tracer, whose two edges came out
    // within coincidence of each other: an `EdgesWithinCoincidence` finding on the union and
    // the rod less the cone (length 3), and a pair the full check could not intersect
    // (`SsiRefused`, length 10). The pin builds all four, valid, the same volumes (union 7
    // faces, the intersection empty). The rod's length 10 runs past both of the cone's ends.
    let doc = Document::default();
    let vcone = 42.0 * PI;
    let cone = cylinder_on_a_cone_ruling(doc).0;
    for (from, len) in [(1.5, 3.0), (-2.0, 10.0)] {
        let rod = rod_turned_on_a_cone_ruling(from, len, 3e-6, doc);
        let vrod = len * PI;
        let want = [
            built(vcone + vrod, 1),
            built(vcone, 0),
            built(0.0, 0),
            built(vrod, 0),
        ];
        case(&format!("rod {len} turned 3e-6"), &cone, &rod, want, doc);
        for which in [UNION, SUBTRACT] {
            for (x, y) in [(&cone, &rod), (&rod, &cone)] {
                let body = result(x, y, which, doc);
                let mut scratch = scx_brep::op::Scratch::new();
                let (stop, settings) =
                    (scx_num::budget::Stop::new(), scx_brep::op::Settings::new());
                let mut cx = scx_brep::op::Cx::new(
                    &doc,
                    &settings,
                    &mut scratch,
                    &stop,
                    &scx_brep::op::NoTrace,
                );
                let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
                assert!(found.list.is_empty(), "{len} {which:?}: {found:?}");
                // The union's four-fin edge's radial order stays undecided, as at w = 0
                // (PF3355); nothing else is.
                assert!(
                    found.undecided.iter().all(|u| matches!(
                        u,
                        scx_check::Undecided::RadialOrder {
                            why: scx_check::Why::Tangent,
                            ..
                        }
                    )),
                    "{len} {which:?}: {found:?}"
                );
            }
        }
    }
}

#[test]
fn a_rod_turned_further_about_a_cone_ruling_touches_across_the_crescent() {
    // PF3410: turned by 1e-5 to 3e-3 either way, the rest of the pair's quartic stands past
    // the tolerance off the ruling (up to about 8e-5 at w = 1e-4) but the crescent between
    // them parts the walls by no more than the tolerance (the two sagittas over that chord):
    // the band reading, one touch along the ruling. Before, the closed form left the pair to
    // the tracer, whose two crossings came out within coincidence of each other:
    // `EdgesWithinCoincidence`, `Slit` and `LoopsCross` findings on the union and on the rod
    // less the cone, the differences and the intersection refused (`SsiPair` uncertified, or
    // `ThinWall` at 3e-3). All four build clean now. The union's four-fin edge, its walls
    // leaving up to about `w` apart against their bends, is ordered by bend: the faces part
    // by no more than the reach between their two crossings (`scx_brep::radial_tie`), and
    // the Full check reads it by the same rule, decided. The intersection is the crescent
    // the touch reading leaves out: empty, the lens recorded `Opened` with a warning. The pin
    // builds 3e-6 and 1e-5 valid and loses the rod's volume or refuses past them (research
    // 88, `cone-ruling-turned-rod-loses-rod`).
    let doc = Document::default();
    let vcone = 42.0 * PI;
    let cone = cylinder_on_a_cone_ruling(doc).0;
    for (from, len) in [(1.5, 3.0), (-2.0, 10.0), (-1.0, 9.0), (0.2, 2.0)] {
        for w in [-1e-4, -1e-5, 1e-5, 3e-5, 1e-4, 1e-3, 3e-3] {
            let rod = rod_turned_on_a_cone_ruling(from, len, w, doc);
            let vrod = len * PI;
            let want = [
                built(vcone + vrod, 1),
                built(vcone, 0),
                built(0.0, 0),
                built(vrod, 0),
            ];
            case(&format!("rod {len} turned {w:e}"), &cone, &rod, want, doc);
            for which in [UNION, SUBTRACT] {
                for (x, y) in [(&cone, &rod), (&rod, &cone)] {
                    let body = result(x, y, which, doc);
                    let found = full_check(&body, doc);
                    assert!(found.list.is_empty(), "{len} {w:e} {which:?}: {found:?}");
                    assert!(
                        found.undecided.is_empty(),
                        "{len} {w:e} {which:?}: {found:?}"
                    );
                }
            }
            // The crescent left out of the intersection: recorded, with a warning (Brett's
            // 12-12 sub-resolution rule).
            let done = super::whole::op(&cone, &rod, INTERSECT, doc).unwrap();
            let removed = done.body.removed();
            assert!(
                !removed.is_empty()
                    && removed
                        .iter()
                        .all(|r| r.how == scx_brep::op::Removal::Opened),
                "{len} {w:e}: {removed:?}"
            );
            assert!(
                done.report.warnings.iter().any(|x| matches!(
                    x.kind,
                    scx_brep::op::WarningKind::FeatureRemoved {
                        how: scx_brep::op::Removal::Opened
                    }
                )),
                "{len} {w:e}: {:?}",
                done.report.warnings
            );
        }
    }
}

#[test]
fn a_rod_turned_past_the_band_about_a_cone_ruling_is_traced_as_main_traces_it() {
    // PF3410 review FIX1: past the band reading (the crescent parting the walls by more than
    // the tolerance) the pair is traced as before. At (1.5, 3) w 5e-3 the trace refuses
    // `ThinWall` and at 5.5e-3 builds all four, the intersection a lens of about 5.9e-8 pi;
    // at (-2, 10) both are `SsiPair` refusals. Main answers each the same. Read within twice
    // the tolerance the band took these pairs and the circle edges' two crossings left the
    // seeds wrong: `Defect(Seeds)` at all of them. No operation here is a defect.
    let doc = Document::default();
    let cone = cylinder_on_a_cone_ruling(doc).0;
    for (from, len) in [(1.5, 3.0), (-2.0, 10.0)] {
        for w in [5e-3, 5.5e-3] {
            let rod = rod_turned_on_a_cone_ruling(from, len, w, doc);
            for (which, (x, y)) in [
                (UNION, (&cone, &rod)),
                (SUBTRACT, (&cone, &rod)),
                (INTERSECT, (&cone, &rod)),
                (SUBTRACT, (&rod, &cone)),
            ] {
                let got = super::whole::op(x, y, which, doc);
                assert!(
                    !matches!(got, Err(crate::BooleanError::Defect(_))),
                    "{from} {w:e} {which:?}: {:?}",
                    got.err()
                );
            }
        }
    }
    let rod = rod_turned_on_a_cone_ruling(1.5, 3.0, 5.5e-3, doc);
    let want = [
        built(45.0 * PI, 0),
        built(42.0 * PI, 0),
        built(5.890_07e-8 * PI, 0),
        built(3.0 * PI, 0),
    ];
    for ((which, (x, y)), w) in [
        (UNION, (&cone, &rod)),
        (SUBTRACT, (&cone, &rod)),
        (INTERSECT, (&cone, &rod)),
        (SUBTRACT, (&rod, &cone)),
    ]
    .into_iter()
    .zip(want)
    {
        let body = super::whole::op(x, y, which, doc).unwrap().body;
        let got = volume(&body);
        assert!(
            (got - w.volume).abs() <= 1e-5 * w.volume,
            "{which:?}: {got} against {}",
            w.volume
        );
    }
}

/// The rod positions (`from`, `len`) the four-fin edge's cuts are asked at: wholly beside
/// the cone (1.5, 3), through both its ends (-2, 10), through its base (-1, 9) and from
/// near its base (0.2, 2).
const ROD_PLACES: [(f64, f64); 4] = [(1.5, 3.0), (-2.0, 10.0), (-1.0, 9.0), (0.2, 2.0)];

/// The volume of the cone (radius 4 to 1 over 0 to 6) and the rod lying on its ruling
/// (`rod_turned_on_a_cone_ruling` at w = 0) on the side `x < d` of the plane `x = d`: half
/// of each, and the slab between `x = 0` and `x = d`. A disc of radius `r` has
/// `r^2 asin(d / r) + d sqrt(r^2 - d^2)` there; the cone's is integrated over its height
/// (Simpson's rule, its error far under the 1e-12 asked), the rod's is its section times
/// `len` (the rod's ends are square to its axis, and the two only touch along the ruling).
fn beside_the_ruling(len: f64, d: f64) -> f64 {
    let slab = |r: f64| r * r * scx_num::fmath::asin(d / r) + d * (r * r - d * d).sqrt();
    let n = 2000;
    let h = 6.0 / f64::from(n);
    let cone_slab: f64 = (0..=n)
        .map(|i| {
            let k = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            k * slab(4.0 - 0.5 * h * f64::from(i))
        })
        .sum::<f64>()
        * h
        / 3.0;
    21.0 * PI + cone_slab + len * (0.5 * PI + slab(1.0))
}

#[test]
fn a_cut_beside_a_rod_lying_on_a_cone_ruling_builds_its_closed_form() {
    // PF3945: the union of the cone and a rod lying on its ruling keeps their touch as a
    // slit in the cone's face, a loop of its own (`build::slit`, BO31b). A later operation's
    // face trace asked that loop's area for its sense, found none, and refused `LoopSense`,
    // at any cut touching the cone's face, beside the edge or 3 mm off it. A slit bounds no
    // area: it is no piece and goes into the piece it lies in, as a hole does. Every cut 1e-3
    // to 0.1 off the edge, either side, now builds its closed-form volume. The pin refuses
    // all within 2e-3 (`LoopLeftOpen`, `Status(1001)`), and at (0.2, 2) 4e-3 too; where it
    // builds, its volumes are these.
    //
    // Full clean but for two readings filed as rows: at 4e-3 (and 1e-2 through the cone's
    // ends) the caps the cut leaves on its plane, one the cone's and one the rod's, part by
    // just over the tolerance and the check leaves the pair `Undecided` (`Exhausted`,
    // PF3965); through both the cone's ends (-2, 10) and through its base (-1, 9) at 1e-3,
    // the cone's strip between the edge and the cut lies wholly within the tolerance of the
    // rod (they part as `1.9 x^2 / 2`, under 1e-6 at 1e-3), the closed SSI proves the strip
    // one surface with the rod, and the check reads the strip's rim at the cone's top as
    // running inside the rod's face, a `FacesCross` (PF3968). At 2e-3 the same strip, as
    // close, is traced as their touch and reads clean.
    let doc = Document::default();
    let cone = cylinder_on_a_cone_ruling(doc).0;
    for (from, len) in ROD_PLACES {
        let rod = rod_turned_on_a_cone_ruling(from, len, 0.0, doc);
        let joined = super::whole::op(&cone, &rod, UNION, doc).unwrap().body;
        for d in [1e-3, 2e-3, 4e-3, 1e-2, 0.1] {
            // The box past `x = d`, and its mirror past `x = -d`.
            for x0 in [d, -d - 20.0] {
                let bx = cuboid([x0, -10.0, -10.0], [x0 + 20.0, 20.0, 20.0], doc);
                let cut = super::whole::op(&joined, &bx, SUBTRACT, doc)
                    .unwrap_or_else(|e| panic!("{from} {d:e} {x0:e}: {e:?}"))
                    .body;
                let (got, want) = (volume(&cut), beside_the_ruling(len, d));
                assert!(
                    (got - want).abs() <= 1e-9 * want,
                    "{from} {d:e} {x0:e}: {got} against {want}"
                );
                if d > 2e-3 {
                    // Past the coincidence the sections are not folded and the cut is the
                    // one main built; at 4e-3 and 1e-2 the check spends its whole budget on
                    // PF3965's undecided caps (88 "PF3945 + PF3976 as built").
                    continue;
                }
                let found = full_check(&cut, doc);
                if d == 1e-3 && from < 0.0 {
                    // PF3968: the strip read as one surface with the rod.
                    assert!(
                        matches!(found.list[..], [scx_check::Finding::FacesCross { .. }]),
                        "{from} {d:e} {x0:e}: {found:?}"
                    );
                } else {
                    assert!(found.list.is_empty(), "{from} {d:e} {x0:e}: {found:?}");
                }
                // PF3965: the two caps on the cut's plane, apart by just past the tolerance.
                assert!(
                    found.undecided.iter().all(|u| matches!(
                        u,
                        scx_check::Undecided::FacesCross {
                            why: scx_check::Why::Exhausted,
                            ..
                        }
                    )),
                    "{from} {d:e} {x0:e}: {found:?}"
                );
            }
        }
    }
}

#[test]
fn a_cut_square_to_the_cone_through_a_rods_touch_keeps_the_cone() {
    // PF3945: the union's touch, a slit in the cone's face, refused `LoopSense` in any later
    // cut of that face. Cut at z 3, the rod lying on the ruling from 1.5 for 3: the cone's
    // frustum under the cut, `(2/3) pi (64 - 2.5^3)`, and the rod's piece, its axis rising
    // `2 / sqrt 5` per unit from `4 / sqrt 5`, `pi (3 sqrt 5 / 2 - 2)` (its ends clear of the
    // cut). The pin keeps the rod's piece alone (docs/12 `cone-rod-touch-cut-drops-the-cone`).
    let doc = Document::default();
    let cone = cylinder_on_a_cone_ruling(doc).0;
    let rod = rod_turned_on_a_cone_ruling(1.5, 3.0, 0.0, doc);
    let joined = super::whole::op(&cone, &rod, UNION, doc).unwrap().body;
    let bx = cuboid([-10.0, -10.0, 3.0], [10.0, 20.0, 20.0], doc);
    let cut = super::whole::op(&joined, &bx, SUBTRACT, doc).unwrap().body;
    let want = PI * (2.0 / 3.0 * (64.0 - 15.625) + 1.5 * 5f64.sqrt() - 2.0);
    let got = volume(&cut);
    assert!((got - want).abs() <= 1e-9 * want, "{got} against {want}");
    let found = full_check(&cut, doc);
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
}

#[test]
fn a_cut_away_from_a_rods_touch_with_a_cone_folds_its_two_sections_into_one_edge() {
    // PF3976: the box's face `d` off the ruling, keeping the side away from the touch, meets
    // the cone's wall in a hyperbola and the rod's in a line beside it, apart by about
    // `1.9 d^2 / 2` (under 1e-6 at 1e-3, 3.8e-6 at 2e-3), inside the coincidence. Kept apart
    // they left the cone's part and the rod's part two shells within the tolerance of each
    // other (`ShellsTouch`); folded, they are one edge of four fins (the two walls and the
    // box face's two caps), the parts' sole link, with the gap recorded and no warning
    // (coordinator 12-14). The walls' order about the folded edge is read at three points
    // (the decision site `WallsOrder`), so the fold is made under `Proofs::Sample` only,
    // the edge marked decided and warned; Prove and Defer leave the sections apart
    // ([`a_fold_of_two_sections_is_a_sampled_decision_under_sample_only`]). The pin refuses
    // all of these (`LoopLeftOpen`, `Status(1001)`); ba1011fe0d answered no body through
    // both the cone's ends turned by -1e-5 (docs/12, fixed in solidcore).
    let doc = Document::default();
    let cone = cylinder_on_a_cone_ruling(doc).0;
    for (from, len) in ROD_PLACES {
        for w in [0.0, -1e-5, 1e-3, 3e-3] {
            let rod = rod_turned_on_a_cone_ruling(from, len, w, doc);
            let joined = super::whole::op(&cone, &rod, UNION, doc).unwrap().body;
            let whole = volume(&joined);
            for d in [1e-3, 2e-3] {
                // The box past `x = -d` (keeping `x < -d`), and past `x = d` the other way.
                for x0 in [-d, d - 20.0] {
                    let bx = cuboid([x0, -10.0, -10.0], [x0 + 20.0, 20.0, 20.0], doc);
                    let cut = super::whole::op_under(&joined, &bx, SUBTRACT, doc, SAMPLE)
                        .unwrap_or_else(|e| panic!("{from} {w:e} {d:e} {x0:e}: {e:?}"));
                    let at = format!("{from} {w:e} {d:e} {x0:e}");
                    assert!(walls_order_only(&cut), "{at}: {:?}", cut.report);
                    let body = &cut.body;
                    // One edge of four fins; two, end to end, where the walls turn through
                    // each other along it (PF3996: through the cone's ends at w 3e-3, d 2e-3,
                    // the cut kept past `x = d`).
                    let fours: Vec<_> = body.edges().filter(|e| e.fins().len() == 4).collect();
                    let turning = from < 0.0 && w == 3e-3 && d == 2e-3 && x0 < -d;
                    assert_eq!(fours.len(), if turning { 2 } else { 1 }, "{at}");
                    for edge in fours {
                        let acc = edge
                            .geometry()
                            .accuracy
                            .as_ref()
                            .map(|r| r.acc.length().mm());
                        assert!(acc.is_some_and(|a| a > 0.0 && a <= 1.1e-5), "{at}: {acc:?}");
                    }
                    if w == 0.0 {
                        let (got, want) = (volume(body), whole - beside_the_ruling(len, d));
                        assert!(
                            (got - want).abs() <= 1e-9 * want,
                            "{at}: {got} against {want}"
                        );
                    }
                    let found = full_check(body, doc);
                    assert!(
                        found.list.is_empty() && found.undecided.is_empty(),
                        "{at}: {found:?}"
                    );
                }
            }
        }
    }
}

#[test]
fn a_cut_beside_a_turned_rods_four_fin_edge_splits_the_union() {
    // PF3945 (PF3410 review FIX3 before it): turned about the ruling by `w`, the rod meets
    // the cone in a crescent about `1.5 w` across, which the union keeps as their touch along
    // the ruling, the four-fin edge, slit in the cone's face. Every box cut 1e-3 to 1e-2 off
    // the edge, either side, now builds (main refused all, `LoopSense`), and the two sides of
    // one plane make up the union: the volumes on each side of it add to the union's.
    //
    // Within 2e-3 the box face's two sections, the cone's and the rod's, lie within the
    // coincidence and are folded into one edge (PF3976), on either side of the touch: Full
    // clean. That holds through the crescent too (`d` under its chord, on the side the rod
    // is turned to), which refused `Defect(Seeds)` before the fold (PF3964). Where the
    // walls' directions off the folded edge turn through each other along it (through the
    // cone's ends at w 3e-3 and d 2e-3), the kept section is cut where they turn and each
    // part folded (PF3996): before, the sections were left apart there, the crescent's side
    // refused `Seeds` and the other two shells (`ShellsTouch`). Where the walls would leave the folded edge against their sections' order on the kept side
    // (w 3e-3, d 2e-3 on the side turned away), the sections are left apart too, and that
    // side builds clean as it did. The pin builds none of these: at w 1e-4 every cut
    // refuses (`Status(1001)`) and from 1e-3 the union itself is not a solid.
    //
    // The folds are the sampled decision `WallsOrder`: the cuts run under `Proofs::Sample`
    // (under Prove the sections stay apart, the crescent's side refused `Seeds` as before).
    // Past 2e-3 only the volumes: the check spends its budget on PF3965's caps there.
    let doc = Document::default();
    let cone = cylinder_on_a_cone_ruling(doc).0;
    for (from, len) in ROD_PLACES {
        for w in [1e-5, -1e-5, 1e-4, 1e-3, 3e-3] {
            let rod = rod_turned_on_a_cone_ruling(from, len, w, doc);
            let joined = super::whole::op(&cone, &rod, UNION, doc).unwrap().body;
            let whole = volume(&joined);
            for d in [1e-3, 2e-3, 4e-3, 1e-2] {
                for x in [d, -d] {
                    let keep = |below: bool| {
                        let x0 = if below { x } else { x - 20.0 };
                        let bx = cuboid([x0, -10.0, -10.0], [x0 + 20.0, 20.0, 20.0], doc);
                        super::whole::op_under(&joined, &bx, SUBTRACT, doc, SAMPLE)
                    };
                    let (below, above) = (
                        keep(true).unwrap_or_else(|e| panic!("{from} {w:e} {x:e} below: {e:?}")),
                        keep(false).unwrap_or_else(|e| panic!("{from} {w:e} {x:e} above: {e:?}")),
                    );
                    let got = volume(&below.body) + volume(&above.body);
                    assert!(
                        (got - whole).abs() <= 1e-9 * whole,
                        "{from} {w:e} {x:e}: {got} against {whole}"
                    );
                    if d > 2e-3 {
                        continue;
                    }
                    for side in [&below, &above] {
                        let found = full_check(&side.body, doc);
                        assert!(
                            found.list.is_empty() && found.undecided.is_empty(),
                            "{from} {w:e} {x:e}: {found:?}"
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn a_cut_where_the_walls_turn_through_each_other_folds_each_part() {
    // PF3996: the rod turned by 3e-3 through both the cone's ends (or its base), cut 2e-3 off
    // the ruling on the side it is turned to. The two sections lie within the coincidence all
    // along, but the walls' directions off them turn through each other along the edge: the
    // angle between them is about `K x - w`, `K = 1 + cos(a) / r` the summed curvatures, so
    // it passes zero where the cone's radius is about 1.8. Folded whole, the finish's check
    // certifies the directions along the edge on the side whose middle reads them in their
    // bends' order and finds them crossing (`RadialOrder`); left apart, the crescent's side
    // refused `Defect(Seeds)` and the other was two shells (`ShellsTouch`). Now the kept
    // section is cut where the walls turn, on the side where their directions agree with
    // their bends (by about the walls' spread), and each part is folded: two edges of four
    // fins end to end, Full clean on both sides, the two volumes adding to the union's.
    // Under Prove the stage folds nothing (`WallsOrder` is sampled): as before.
    use scx_num::cert::Proofs;
    let doc = Document::default();
    let cone = cylinder_on_a_cone_ruling(doc).0;
    for (from, len) in [(-2.0, 10.0), (-1.0, 9.0)] {
        let rod = rod_turned_on_a_cone_ruling(from, len, 3e-3, doc);
        let joined = super::whole::op(&cone, &rod, UNION, doc).unwrap().body;
        let whole = volume(&joined);
        let d = 2e-3;
        let cut = |x0: f64, proofs| {
            let bx = cuboid([x0, -10.0, -10.0], [x0 + 20.0, 20.0, 20.0], doc);
            super::whole::op_under(&joined, &bx, SUBTRACT, doc, proofs)
        };
        let mut got = 0.0;
        for x0 in [d, d - 20.0] {
            let at = format!("{from} {x0:e}");
            let done = cut(x0, SAMPLE).unwrap_or_else(|e| panic!("{at}: {e:?}"));
            assert!(walls_order_only(&done), "{at}: {:?}", done.report);
            let body = &done.body;
            let fours: Vec<_> = body.edges().filter(|e| e.fins().len() == 4).collect();
            // The touch's edge along the ruling stays on the side holding it.
            let folded: Vec<_> = fours
                .iter()
                .filter(|e| e.geometry().accuracy.is_some())
                .collect();
            let [e1, e2] = folded[..] else {
                panic!("{at}: {} folded edges", folded.len());
            };
            let [a, b] = [e1, e2].map(|e| e.geometry().ends);
            assert!(a.iter().any(|v| b.contains(v)), "{at}: {a:?} {b:?}");
            let found = full_check(body, doc);
            assert!(
                found.list.is_empty() && found.undecided.is_empty(),
                "{at}: {found:?}"
            );
            got += volume(body);
        }
        assert!(
            (got - whole).abs() <= 1e-9 * whole,
            "{from}: {got} against {whole}"
        );
        // Prove folds nothing: the crescent's side refuses, the other is two shells.
        assert!(
            matches!(
                cut(d, Proofs::Prove),
                Err(crate::BooleanError::Defect(
                    crate::error::BooleanDefect::Seeds { .. }
                ))
            ),
            "{from}"
        );
        let apart = cut(d - 20.0, Proofs::Prove).unwrap();
        assert!(
            apart.report.warnings.is_empty(),
            "{from}: {:?}",
            apart.report
        );
        let found = full_check(&apart.body, doc);
        assert!(
            !found.list.is_empty()
                && found
                    .list
                    .iter()
                    .all(|f| matches!(f, scx_check::Finding::ShellsTouch { .. })),
            "{from}: {found:?}"
        );
    }
}

/// `body` less what lies on the ruling's side of `x = d` between the heights `z`, turned over for
/// a turn `w` the other way: what is left keeps the side the walls' other crossing runs on.
fn cut_beside_the_ruling(body: &Brep, d: f64, w: f64, z: [f64; 2], doc: Document) -> Brep {
    let (lo, hi) = if w > 0.0 { (-20.0, d) } else { (-d, 20.0) };
    let bx = cuboid([lo, -10.0, z[0]], [hi, 20.0, z[1]], doc);
    super::whole::op(body, &bx, SUBTRACT, doc).unwrap().body
}

/// All heights, and a stretch inside three of the [`ROD_PLACES`]' touches.
const ALL: [f64; 2] = [-10.0, 20.0];
const MIDDLE: [f64; 2] = [2.2, 3.1];

/// Where a rod of [`ROD_PLACES`] runs beside the cone: its heights along the ruling, whose
/// direction climbs `2 / sqrt 5`, within the cone's 0 to 6.
fn beside_the_cone(from: f64, len: f64) -> [f64; 2] {
    let rise = 2.0 / 5.0f64.sqrt();
    [(from * rise).max(0.0), ((from + len) * rise).min(6.0)]
}

/// The heights of `body`'s edges of four fins, each held to have about it one of the cone's wall
/// and the rod's cut there, with the plane of the cut, and the other on both its sides. The walls lean apart
/// by under 1e-6 there, so heights are read to 1e-6.
fn four_fin_heights(body: &Brep, tag: &str) -> Vec<[f64; 2]> {
    let mut out = Vec::new();
    for e in body.edges().filter(|e| e.fins().len() == 4) {
        let mut kinds = [0; 3];
        for fin in e.fins() {
            match body.face(fin.face).unwrap().surface() {
                Surface::Cone(_) => kinds[0] += 1,
                Surface::Cylinder(_) => kinds[1] += 1,
                Surface::Plane(_) => kinds[2] += 1,
                s => panic!("{tag}: {s:?}"),
            }
        }
        assert!(matches!(kinds, [1, 2, 1] | [2, 1, 1]), "{tag}: {kinds:?}");
        let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("{tag}: no curve");
        };
        let [p, q] = [interval.min(), interval.max()].map(|t| curve.point(t).z);
        out.push([p.min(q), p.max(q)]);
    }
    out.sort_by(|p, q| p[0].total_cmp(&q[0]));
    out
}

/// The union of `a` and `b`, touching along edges of four fins over the heights `want` and
/// nowhere else: their volumes added, and Full clean, in either order.
fn joined_over(a: &Brep, b: &Brep, want: &[[f64; 2]], tag: &str, doc: Document) {
    let sum = volume(a) + volume(b);
    for (order, x, y) in [("ab", a, b), ("ba", b, a)] {
        let tag = format!("{tag} {order}");
        let body = super::whole::op(x, y, UNION, doc)
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"))
            .body;
        let got = volume(&body);
        assert!((got - sum).abs() <= 1e-9 * sum, "{tag}: {got} {sum}");
        let fours = four_fin_heights(&body, &tag);
        assert!(
            fours.len() == want.len()
                && fours
                    .iter()
                    .flatten()
                    .zip(want.iter().flatten())
                    .all(|(p, q)| (p - q).abs() <= 1e-6),
            "{tag}: {fours:?} {want:?}"
        );
        clean_but_for(&body, 0, &tag, doc);
    }
}

#[test]
fn a_cone_cut_short_of_a_rods_ruling_is_joined_to_the_rod_along_its_edge() {
    // PF6944: the cone is cut 1e-3 beside the ruling a rod turned by 1e-3 lies on, and keeps the
    // side the walls' other crossing runs on, 1.47e-3 off the ruling at radius 2.5. The walls part
    // by under 1e-6 from the cone's new edge to that crossing: one touch, which the edge carries.
    // The union is the two solids joined there by one edge of four fins as long as the two run
    // beside each other, their volumes added, and Full is clean, in either order.
    let doc = Document::default();
    let cone = cylinder_on_a_cone_ruling(doc).0;
    for (from, len) in ROD_PLACES {
        for w in [1e-3, -1e-3] {
            let part = cut_beside_the_ruling(&cone, 1e-3, w, ALL, doc);
            let rod = rod_turned_on_a_cone_ruling(from, len, w, doc);
            let want = [beside_the_cone(from, len)];
            joined_over(&part, &rod, &want, &format!("{from} {w:e}"), doc);
        }
    }
}

#[test]
fn a_rod_cut_short_of_the_ruling_carries_the_touch_as_a_cone_does() {
    // PF6944: the edge that carries the touch is the rod's where the rod alone is cut, and the
    // nearer to the crossing of the two, the cone's 1e-3 off the ruling, where the rod is cut
    // 5e-4 off it too. Cut away over the middle, the cone touches the rod in two stretches, an
    // edge along each.
    let doc = Document::default();
    let cone = cylinder_on_a_cone_ruling(doc).0;
    for (from, len) in ROD_PLACES {
        for w in [1e-3, -1e-3] {
            let rod = rod_turned_on_a_cone_ruling(from, len, w, doc);
            let part = cut_beside_the_ruling(&cone, 1e-3, w, ALL, doc);
            let [lo, hi] = beside_the_cone(from, len);
            let less = |d: f64| cut_beside_the_ruling(&rod, d, w, ALL, doc);
            joined_over(
                &cone,
                &less(1e-3),
                &[[lo, hi]],
                &format!("rod {from} {w:e}"),
                doc,
            );
            joined_over(
                &part,
                &less(5e-4),
                &[[lo, hi]],
                &format!("both {from} {w:e}"),
                doc,
            );
            let gone = cut_beside_the_ruling(&part, 1.0, w, MIDDLE, doc);
            let split = [[lo, MIDDLE[0]], [MIDDLE[1], hi]];
            let want = if hi > MIDDLE[1] {
                &split[..]
            } else {
                &[[lo, hi]][..]
            };
            joined_over(&gone, &rod, want, &format!("split {from} {w:e}"), doc);
        }
    }
}

/// `rod` cut off past 3 along the ruling by a plane through it there, that leans `lean` along the ruling
/// for each unit across it.
fn cut_off_leaning(rod: &Brep, lean: f64, doc: Document) -> Brep {
    let s5 = 5.0f64.sqrt();
    let d = [0.0, -1.0 / s5, 2.0 / s5];
    let at = [0.0, 4.0 + 3.0 * d[1], 3.0 * d[2]];
    let l = (1.0 + lean * lean).sqrt();
    let n = [lean / l, d[1] / l, d[2] / l];
    let across = [-1.0 / l, d[1] * lean / l, d[2] * lean / l];
    let past = cyl(at, n, across, 30.0, 30.0, doc);
    super::whole::op(rod, &past, SUBTRACT, doc).unwrap().body
}

#[test]
fn a_side_leaning_across_the_crescent_ends_the_touch_at_the_edge() {
    // PF6944: the rod is cut off by a plane that leans on the ruling, 0.7 along for each unit
    // across, through the ruling 3 along it: it meets the cone's edge, 1e-3 off the ruling, 7e-4
    // before or after that, and the walls' other crossing about 3e-4 farther still. The side
    // itself runs beside that last bit of the crossing. One edge of four fins, to where the side
    // meets the cone's edge.
    let doc = Document::default();
    let cone = cylinder_on_a_cone_ruling(doc).0;
    let s5 = 5.0f64.sqrt();
    let d = [0.0, -1.0 / s5, 2.0 / s5];
    for w in [1e-3, -1e-3] {
        for lean in [0.7, -0.7] {
            let rod = rod_turned_on_a_cone_ruling(1.5, 3.0, w, doc);
            let part = cut_beside_the_ruling(&cone, 1e-3, w, ALL, doc);
            let short = cut_off_leaning(&rod, lean, doc);
            let end = (3.0 - lean * 1e-3 * w.signum()) * d[2];
            let want = [[1.5 * d[2], end]];
            joined_over(&part, &short, &want, &format!("{w:e} {lean}"), doc);
        }
    }
}

/// `b` moved to x 2000.
fn far_out(b: &Brep, doc: Document) -> Brep {
    use scx_num::math::Affine;
    use scx_num::vector3d::Vec3;
    let mut d = b.edit();
    d.transform(&Affine::translation(Vec3::new(2000.0, 0.0, 0.0)), &doc)
        .unwrap();
    d.finish(&doc).map(|(b, _)| b).unwrap()
}

#[test]
fn the_touch_beside_a_ruling_is_joined_far_from_the_origin_too() {
    // PF6944: the unions of the three tests above, both bodies moved to x 2000: the cone cut, the
    // rod cut, both cut, and the cone cut away over the middle.
    let doc = Document::default();
    let cone = cylinder_on_a_cone_ruling(doc).0;
    for (from, len) in ROD_PLACES {
        for w in [1e-3, -1e-3] {
            let rod = rod_turned_on_a_cone_ruling(from, len, w, doc);
            let part = cut_beside_the_ruling(&cone, 1e-3, w, ALL, doc);
            let gone = cut_beside_the_ruling(&part, 1.0, w, MIDDLE, doc);
            let less = |d: f64| cut_beside_the_ruling(&rod, d, w, ALL, doc);
            let [lo, hi] = beside_the_cone(from, len);
            let one = vec![[lo, hi]];
            let two = if hi > MIDDLE[1] {
                vec![[lo, MIDDLE[0]], [MIDDLE[1], hi]]
            } else {
                one.clone()
            };
            for (name, a, b, want) in [
                ("cone", &part, &rod, &one),
                ("rod", &cone, &less(1e-3), &one),
                ("both", &part, &less(5e-4), &one),
                ("split", &gone, &rod, &two),
            ] {
                let (a, b) = (far_out(a, doc), far_out(b, doc));
                joined_over(&a, &b, want, &format!("far {name} {from} {w:e}"), doc);
            }
        }
    }
}

/// The cone's wall and the rod's in `ops`, a side each.
fn walls(ops: crate::geom::Operands<'_>) -> [scx_brep::FaceId; 2] {
    [ops.a, ops.b].map(|body| {
        body.faces()
            .find(|f| matches!(f.surface(), Surface::Cone(_) | Surface::Cylinder(_)))
            .unwrap()
            .id()
    })
}

#[test]
fn a_section_beside_a_ruling_is_left_out_only_where_an_edge_in_contact_runs_beside_it() {
    // PF6944, the selection itself: what is left of the section the closed form answers, with
    // stage 2's evidence as found and with some of it taken away. Three bodies: the cone cut 1e-3
    // off the ruling; cut away over the middle, so the section is in two pieces with an edge
    // beside each; and the rod, cut 5e-4 off it, starting at 1.2e-3 over the middle, nearer the
    // crossing than the cone's edge, so the edge in contact changes from the cone's to the rod's
    // and back.
    use crate::faceface::uncarried_of;
    use crate::geom::Operands;
    use scx_num::budget::{Budget, Stop};
    use scx_ssi::analytic::{Contact, Intersection, IntersectionCurve, SharedCrescent};
    use scx_surface::Closed;

    let doc = Document::default();
    let cone = cylinder_on_a_cone_ruling(doc).0;
    let w = 1e-3;
    let rod = rod_turned_on_a_cone_ruling(1.5, 3.0, w, doc);
    let part = cut_beside_the_ruling(&cone, 1e-3, w, ALL, doc);
    let split = cut_beside_the_ruling(&part, 1.0, w, MIDDLE, doc);
    let near = cut_beside_the_ruling(&rod, 5e-4, w, ALL, doc);
    let turns = cut_beside_the_ruling(&near, 1.2e-3, w, MIDDLE, doc);
    let [lo, hi] = beside_the_cone(1.5, 3.0);
    let heights = |c: &IntersectionCurve| {
        let [p, q] = [c.span.min(), c.span.max()].map(|t| c.curve.point(t).z);
        [p.min(q), p.max(q)]
    };
    let same = |got: &[[f64; 2]], want: &[[f64; 2]]| {
        got.len() == want.len()
            && got
                .iter()
                .flatten()
                .zip(want.iter().flatten())
                .all(|(p, q)| (p - q).abs() <= 1e-5)
    };
    for (name, x, y) in [
        ("part", &part, &rod),
        ("split", &split, &rod),
        ("turns", &part, &turns),
    ] {
        for (a, b) in [(x, y), (y, x)] {
            let ops = Operands { a, b };
            let found =
                || crate::boolean::interfere(ops, &mut Budget::unlimited(), &Stop::new()).unwrap();
            let ids = walls(ops);
            let faces = [ops.a.face(ids[0]).unwrap(), ops.b.face(ids[1]).unwrap()];
            let reach = ops.coincidence(None, None);
            let Some(SharedCrescent::Beside(line)) = crate::crescent::touch(faces, reach) else {
                panic!("{name}: not beside");
            };
            let accuracy = scx_num::units::Accuracy::ZERO;
            let closed = scx_ssi::analytic::intersect(
                faces[0].surface(),
                &faces[0].uv_box().unwrap(),
                faces[1].surface(),
                &faces[1].uv_box().unwrap(),
                [accuracy, accuracy],
                ops.a.resolution(),
            );
            let left = |found: &crate::boolean::Interference| match uncarried_of(
                ops,
                found,
                ids,
                &line,
                closed.clone(),
            ) {
                Closed::Solved(Intersection::Empty) => Vec::new(),
                Closed::Solved(Intersection::Pieces { curves, points }) => {
                    assert!(points.is_empty(), "{name}");
                    assert!(
                        curves.iter().all(|c| c.contact == Contact::Tangent),
                        "{name}"
                    );
                    let mut at: Vec<[f64; 2]> = curves.iter().map(heights).collect();
                    at.sort_by(|p, q| p[0].total_cmp(&q[0]));
                    // Stretches that meet at the end of an edge are read as one.
                    let mut joined: Vec<[f64; 2]> = Vec::new();
                    for [p, q] in at {
                        match joined.last_mut() {
                            Some(last) if p - last[1] <= 2e-5 => last[1] = q,
                            _ => joined.push([p, q]),
                        }
                    }
                    joined
                }
                other => panic!("{name}: {other:?}"),
            };
            let whole = [[lo, hi]];
            // As stage 2 found it, every piece has its edge.
            assert!(left(&found()).is_empty(), "{name}: {:?}", left(&found()));
            // No answer in closed form stays none, whatever the edges show.
            assert_eq!(
                uncarried_of(ops, &found(), ids, &line, Closed::General),
                Closed::General,
                "{name}"
            );
            // Nothing found, or found at samples only: the section as it was answered.
            let mut none = found();
            none.spans.clear();
            assert!(same(&left(&none), &whole), "{name}: {:?}", left(&none));
            let mut read = found();
            for s in &mut read.spans {
                s.ranged = true;
            }
            assert!(same(&left(&read), &whole), "{name}: {:?}", left(&read));
            // One of the walls' spans along the crescent missing: what it alone ran beside stays, with
            // the part between two such edges where the cone is cut away, and no more.
            let long = |s: &crate::contact::Span| {
                let body = ops.of(s.side);
                let own = body.edge(s.edge).unwrap();
                let scx_brep::EdgeShape::Curve { curve, .. } = own.shape() else {
                    return None;
                };
                let k = usize::from(s.side == crate::geom::Side::B);
                let [p, q] = [s.t.min(), s.t.max()].map(|t| curve.point(t).z);
                (s.face == ids[1 - k]
                    && own.fins().any(|f| f.face == ids[k])
                    && (p - q).abs() > 0.5)
                    .then_some([p.min(q), p.max(q)])
            };
            let all: Vec<[f64; 2]> = found().spans.iter().filter_map(long).collect();
            assert_eq!(
                all.len(),
                if name == "part" { 1 } else { 2 },
                "{name}: {all:?}"
            );
            for gone in &all {
                let mut some = found();
                some.spans.retain(|s| long(s).as_ref() != Some(gone));
                let [p, q] = *gone;
                let want = match name {
                    "part" => vec![[lo, hi]],
                    "split" if p < MIDDLE[0] => vec![[lo, MIDDLE[1]]],
                    "split" => vec![[MIDDLE[0], hi]],
                    // The cone's edge, long, or the rod's over the middle.
                    _ if q - p > 1.0 => vec![[lo, MIDDLE[0]], [MIDDLE[1], hi]],
                    _ => vec![MIDDLE],
                };
                assert!(same(&left(&some), &want), "{name}: {:?}", left(&some));
            }
            // Each span over a half of its run only, its open end at no merged point: the section
            // as it was answered. But where the rod steps, the cone's half, from z 2.854
            // (`8 - 0.002 cosh t` at the middle `t`) up, passes the merged point of the upper step
            // at 3.1: from there on it is a whole piece, and shows as much.
            let mut short = found();
            for s in &mut short.spans {
                if long(s).is_some() {
                    s.t = scx_num::extent1d::Extent1d::new(s.t.min(), s.t.mid()).unwrap();
                }
            }
            let got = left(&short);
            let want = [[lo, if name == "turns" { MIDDLE[1] } else { hi }]];
            assert!(same(&got, &want), "{name}: {got:?}");
        }
    }
}

#[test]
fn a_touch_that_steps_to_another_edge_is_never_joined_wrongly() {
    // PF6944: over the middle the edge in contact starts nearer the crossing, 1.2e-3 off the
    // ruling, on the rod or on the cone itself. The contact is one chain of edges, its two steps
    // across the crescent among them, and the section beside it is left out. An edge of four fins
    // along each step has the two solids on it in no order a body here can hold: the union is
    // refused by name, or right.
    let doc = Document::default();
    let cone = cylinder_on_a_cone_ruling(doc).0;
    for (from, len) in ROD_PLACES {
        for w in [1e-3, -1e-3] {
            let rod = rod_turned_on_a_cone_ruling(from, len, w, doc);
            let part = cut_beside_the_ruling(&cone, 1e-3, w, ALL, doc);
            let near = cut_beside_the_ruling(&rod, 5e-4, w, ALL, doc);
            let turns = cut_beside_the_ruling(&near, 1.2e-3, w, MIDDLE, doc);
            let steps = cut_beside_the_ruling(&part, 1.2e-3, w, MIDDLE, doc);
            for (name, a, b) in [("turns", &part, &turns), ("steps", &steps, &rod)] {
                let sum = volume(a) + volume(b);
                for (x, y) in [(a, b), (b, a)] {
                    let tag = format!("{name} {from} {w:e}");
                    match super::whole::op(x, y, UNION, doc) {
                        Ok(done) => {
                            let got = volume(&done.body);
                            assert!((got - sum).abs() <= 1e-9 * sum, "{tag}: {got} {sum}");
                            clean_but_for(&done.body, 0, &tag, doc);
                        }
                        Err(e) => assert!(
                            matches!(
                                e,
                                crate::BooleanError::Unsupported(
                                    crate::BooleanUnsupported::NonManifold { .. }
                                )
                            ),
                            "{tag}: {e:?}"
                        ),
                    }
                }
            }
        }
    }
}

/// The mode the folds of `WallsOrder` are made under.
const SAMPLE: scx_num::cert::Proofs = scx_num::cert::Proofs::Sample;

/// Whether `done` warns of the decision `WallsOrder` and of nothing else, and records it on
/// the body.
fn walls_order_only(done: &scx_brep::op::Done<crate::NoItems>) -> bool {
    use scx_num::cert::Owed;
    let warned = &done.report.warnings;
    !warned.is_empty()
        && warned.iter().all(|w| {
            matches!(
                w.kind,
                scx_brep::op::WarningKind::Decided {
                    owed: Owed::WallsOrder
                }
            )
        })
        && scx_brep::op::decided(&done.body)
            .iter()
            .any(|&(_, o)| o == Owed::WallsOrder)
}

#[test]
fn a_fold_of_two_sections_is_a_sampled_decision_under_sample_only() {
    // PF3976, the decision site `WallsOrder` (Owed 212): the rod on the ruling from 1.5,
    // cut 2e-3 off it keeping the side away from the touch. Under `Proofs::Sample` the two
    // sections are folded into one edge of four fins, the walls' order read at three points
    // of it: Full clean, the edge marked decided and warned. Under Prove and Defer the order
    // is not proved over the edge, so no fold is made: the cone's part and the rod's are two
    // shells within the tolerance of each other (`ShellsTouch`), as before the fold, unmarked.
    // Every mode builds the closed-form volume.
    use scx_num::cert::Proofs;
    let doc = Document::default();
    let cone = cylinder_on_a_cone_ruling(doc).0;
    let rod = rod_turned_on_a_cone_ruling(1.5, 3.0, 0.0, doc);
    let joined = super::whole::op(&cone, &rod, UNION, doc).unwrap().body;
    let want = volume(&joined) - beside_the_ruling(3.0, 2e-3);
    let bx = cuboid([-2e-3, -10.0, -10.0], [20.0 - 2e-3, 20.0, 20.0], doc);
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let cut = super::whole::op_under(&joined, &bx, SUBTRACT, doc, proofs).unwrap();
        let got = volume(&cut.body);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{proofs:?}: {got} against {want}"
        );
        let fours = cut.body.edges().filter(|e| e.fins().len() == 4).count();
        let found = full_check(&cut.body, doc);
        if proofs == Proofs::Sample {
            assert!(walls_order_only(&cut), "{:?}", cut.report);
            assert_eq!(fours, 1);
            assert!(
                found.list.is_empty() && found.undecided.is_empty(),
                "{found:?}"
            );
        } else {
            assert!(
                cut.report.warnings.is_empty(),
                "{proofs:?}: {:?}",
                cut.report
            );
            assert!(scx_brep::op::decided(&cut.body).is_empty(), "{proofs:?}");
            assert_eq!(fours, 0, "{proofs:?}");
            assert!(
                !found.list.is_empty()
                    && found
                        .list
                        .iter()
                        .all(|f| matches!(f, scx_check::Finding::ShellsTouch { .. })),
                "{proofs:?}: {found:?}"
            );
        }
    }
}

/// `body`'s Full check.
fn full_check(body: &Brep, doc: Document) -> scx_check::Findings {
    let mut scratch = scx_brep::op::Scratch::new();
    let (stop, settings) = (scx_num::budget::Stop::new(), scx_brep::op::Settings::new());
    let mut cx =
        scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
    scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap()
}

#[test]
fn a_rod_turned_about_a_cone_ruling_through_both_ends_unites_either_way() {
    // PF3390 (cross-review-1): turned by 5e-6 or 6e-6 either way, the rest of the pair's
    // quartic stands up to 8.2e-6 off the ruling at the cone's base (radius 4) and 5.3e-6 at
    // its top (radius 1), inside the tolerance: the pair touches along the ruling. The rims'
    // vertices merge midway between the ruling's and the rest's feet, so the cone's face,
    // cut along the ruling, covers its top end twice over about 3e-6 mm of it and its base
    // end not at all. The face check held the base rim to the top's width in `u`, four times
    // as long there (a zone past), and refused the union's draft (`Defect(Build)`) wherever
    // the top's width was the wider; the pin builds all four, valid.
    let doc = Document::default();
    let vcone = 42.0 * PI;
    let cone = cylinder_on_a_cone_ruling(doc).0;
    for (from, len) in [(-2.0, 10.0), (-1.0, 9.0)] {
        for w in [-6e-6, -5e-6, 5e-6, 6e-6] {
            let rod = rod_turned_on_a_cone_ruling(from, len, w, doc);
            let vrod = len * PI;
            let want = [
                built(vcone + vrod, 1),
                built(vcone, 0),
                built(0.0, 0),
                built(vrod, 0),
            ];
            case(&format!("rod {len} turned {w:e}"), &cone, &rod, want, doc);
            let body = result(&cone, &rod, UNION, doc);
            let mut scratch = scx_brep::op::Scratch::new();
            let (stop, settings) = (scx_num::budget::Stop::new(), scx_brep::op::Settings::new());
            let mut cx =
                scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
            let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(found.list.is_empty(), "{len} {w:e}: {found:?}");
        }
    }
}

/// The cone r 0.5 to 0.05 over 9 about z and a radius-0.5 rod along its ruling through
/// `(0.4775, 0, 0.45)`, 0.9 slant long, its axis on the cone's inner side turned about the
/// ruling by `w` towards y: the rod's curvature across the ruling is near the cone's at its
/// base.
fn rod_turned_inside_a_slender_cone(w: f64, doc: Document) -> (Brep, Brep) {
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let radii = [Length::from_mm(0.5), Length::from_mm(0.05)];
    let cone = scx_testkit::bodies::made::cone(&f, radii, Length::from_mm(9.0), &doc)
        .unwrap()
        .body;
    let s = 1.0025f64.sqrt();
    let (d, n) = ([-0.05 / s, 0.0, 1.0 / s], [1.0 / s, 0.0, 0.05 / s]);
    let (sw, cw) = (scx_num::fmath::sin(w), scx_num::fmath::cos(w));
    let side = [n[0] * cw, sw, n[2] * cw];
    let o = [0.4775 - 0.5 * side[0], -0.5 * side[1], 0.45 - 0.5 * side[2]];
    let x = [
        side[1] * d[2] - side[2] * d[1],
        side[2] * d[0] - side[0] * d[2],
        side[0] * d[1] - side[1] * d[0],
    ];
    (cone, cyl(o, d, x, 0.5, 0.9 * s, doc))
}

#[test]
fn a_rod_osculating_a_slender_cone_turned_about_its_ruling_builds_as_the_pin() {
    // PF3431: turned by 1e-6 to 4.7e-6 the rod still lies within PF3335's turn bound of the
    // cone along their ruling, but the pair's own rest crosses the cone up to 1.03e-4 off
    // it near the cone's base, where the rod's curvature across the ruling is near the
    // cone's. The crescent between them is a few 1e-8 thick, so the pair is one touch along
    // the ruling (PF3410's band reading), now with the crescent reported. Before, the turn
    // rule answered the touch with no crescent, and the cone less the rod refused
    // `ThinnerThanResolution` (the cone's face against the rod's). The pin builds all four,
    // valid, the volumes as unturned.
    let doc = Document::default();
    let want = [
        built(2.732_880_500_167, 0),
        built(2.025_139_131_720, 0),
        built(0.590_236_752_394, 0),
        built(0.117_504_616_054, 1),
    ];
    for w in [
        0.0,
        1e-6,
        3e-6,
        4.714_251_748_134_595e-6,
        -4.714_251_748_134_595e-6,
    ] {
        let (cone, rod) = rod_turned_inside_a_slender_cone(w, doc);
        case(&format!("slender cone turned {w}"), &cone, &rod, want, doc);
        for (x, y, which) in [(&cone, &rod, SUBTRACT), (&rod, &cone, SUBTRACT)] {
            let body = result(x, y, which, doc);
            let mut scratch = scx_brep::op::Scratch::new();
            let (stop, settings) = (scx_num::budget::Stop::new(), scx_brep::op::Settings::new());
            let mut cx =
                scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
            let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(found.list.is_empty(), "{w}: {found:?}");
            assert!(
                found.undecided.iter().all(|u| matches!(
                    u,
                    scx_check::Undecided::RadialOrder {
                        why: scx_check::Why::Tangent,
                        ..
                    }
                )),
                "{w}: {found:?}"
            );
        }
    }
}

/// A cone and a rod sharing a ruling (row PF3990): the cone from `radii[0]` to `radii[1]` over
/// `h` about z and a rod of radius `r` along its ruling through `(radii[0], 0, 0)` between the
/// heights `at`, outside the cone (`out` 1) or inside (`-1`), its axis turned about the ruling
/// by `w` towards y. Each seam lies on the ruling, turned off it by `seams` (cone, rod).
#[derive(Clone, Copy)]
struct OnRuling {
    radii: [f64; 2],
    h: f64,
    r: f64,
    out: f64,
    at: [f64; 2],
    w: f64,
    seams: [f64; 2],
    /// The whole turned about an axis off the frame's own and moved far off.
    placed: bool,
}

/// The cones and rods of the row's grid: the slender cone's rod, and those of cones 1 and 3.
const SLENDER: OnRuling = OnRuling {
    radii: [0.5, 0.05],
    h: 9.0,
    r: 0.5,
    out: -1.0,
    at: [0.45, 1.35],
    w: 0.0,
    seams: [0.0; 2],
    placed: false,
};
const WIDENING: OnRuling = OnRuling {
    radii: [1.0, 2.5],
    h: 5.0,
    r: 1.0,
    out: -1.0,
    at: [0.25, 0.75],
    w: 0.0,
    seams: [0.0; 2],
    placed: false,
};
const NARROWING: OnRuling = OnRuling {
    radii: [4.0, 3.4],
    h: 6.0,
    r: 3.0,
    out: -1.0,
    at: [0.3, 0.9],
    w: 0.0,
    seams: [0.0; 2],
    placed: false,
};

impl OnRuling {
    fn slope(self) -> f64 {
        (self.radii[1] - self.radii[0]) / self.h
    }

    /// The length of the ruling over a unit of height.
    fn slant(self) -> f64 {
        scx_num::fmath::hypot(self.slope(), 1.0)
    }

    /// The ruling's unit direction, and the cone's outward normal along it.
    fn axes(self) -> [[f64; 3]; 2] {
        let (k, s) = (self.slope(), self.slant());
        [[k / s, 0.0, 1.0 / s], [1.0 / s, 0.0, -k / s]]
    }

    /// The direction `v` where the fixture stands.
    fn turned(self, v: [f64; 3]) -> [f64; 3] {
        if !self.placed {
            return v;
        }
        // About (2, 3, 6) / 7 by the angle of cosine 3 / 5.
        let (n, c, s) = ([2.0 / 7.0, 3.0 / 7.0, 6.0 / 7.0], 0.6, 0.8);
        let dot = n[0] * v[0] + n[1] * v[1] + n[2] * v[2];
        let cross = [
            n[1] * v[2] - n[2] * v[1],
            n[2] * v[0] - n[0] * v[2],
            n[0] * v[1] - n[1] * v[0],
        ];
        [0, 1, 2].map(|i| v[i] * c + cross[i] * s + n[i] * dot * (1.0 - c))
    }

    /// The point `p` where the fixture stands.
    fn point(self, p: [f64; 3]) -> [f64; 3] {
        let v = self.turned(p);
        if self.placed {
            [v[0] + 117.0, v[1] - 61.0, v[2] + 43.0]
        } else {
            v
        }
    }

    /// The rod's base centre, its axis `d`, the direction from the ruling away from the cone at `out`
    /// 1, and `d` cross that, before the whole is placed.
    fn rod_axes(self) -> [[f64; 3]; 4] {
        let [d, n] = self.axes();
        let (sw, cw) = (scx_num::fmath::sin(self.w), scx_num::fmath::cos(self.w));
        let side = [n[0] * cw, sw, n[2] * cw];
        // `d x side`.
        let across = [
            d[1] * side[2] - d[2] * side[1],
            d[2] * side[0] - d[0] * side[2],
            d[0] * side[1] - d[1] * side[0],
        ];
        let q = self.out * self.r;
        let base = [self.radii[0] + self.slope() * self.at[0], 0.0, self.at[0]];
        [[0, 1, 2].map(|i| base[i] + q * side[i]), d, side, across]
    }

    /// The part of the rod, its axis on the cone's inner side, between its wall from the angle
    /// `turn[0]` to `turn[1]` about it (0 on the ruling) and the plane through that arc's ends:
    /// its rims are split there and its wall ends on two edges along the axis.
    fn part_of_rod(self, turn: [f64; 2], doc: Document) -> Brep {
        use scx_num::fmath::sin_cos;
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        use scx_num::vector2d::Point2;
        use scx_num::vector3d::{Point3, Vec3};
        use scx_planar::{Region, Segment};
        let vec = |v: [f64; 3]| Vec3::new(v[0], v[1], v[2]);
        let [o, d, side, _] = self.rod_axes();
        let o = self.point(o);
        let f = Frame::new(
            Point3::new(o[0], o[1], o[2]),
            vec(self.turned(d)),
            vec(self.turned(side)),
        )
        .unwrap();
        let [p, q] = turn.map(|t| {
            let (s, c) = sin_cos(t);
            Point2::new(self.r * c, self.r * s)
        });
        let region = Region::new(
            vec![
                Segment::arc(Point2::new(0.0, 0.0), p, q, Sense::Forward),
                Segment::line(q, p),
            ],
            vec![],
            doc.resolution(),
        )
        .unwrap();
        let span = scx_testkit::bodies::made::Span {
            start: Length::ZERO,
            end: Length::from_mm((self.at[1] - self.at[0]) * self.slant()),
        };
        scx_testkit::bodies::made::extrude(&region, &f, span, &doc)
            .unwrap()
            .body
    }

    fn bodies(self, doc: Document) -> (Brep, Brep) {
        use scx_num::fmath::{cos, sin};
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_num::vector3d::{Point3, Vec3};
        let vec = |v: [f64; 3]| Vec3::new(v[0], v[1], v[2]);
        let [a, b] = self.seams;
        let o = self.point([0.0; 3]);
        let f = Frame::new(
            Point3::new(o[0], o[1], o[2]),
            vec(self.turned(Z)),
            vec(self.turned([cos(a), sin(a), 0.0])),
        )
        .unwrap();
        let radii = self.radii.map(Length::from_mm);
        let cone = scx_testkit::bodies::made::cone(&f, radii, Length::from_mm(self.h), &doc)
            .unwrap()
            .body;
        let [o, d, side, across] = self.rod_axes();
        let x = [0, 1, 2].map(|i| side[i] * cos(b) + across[i] * sin(b));
        let long = (self.at[1] - self.at[0]) * self.slant();
        let rod = cyl(
            self.point(o),
            self.turned(d),
            self.turned(x),
            self.r,
            long,
            doc,
        );
        (cone, rod)
    }

    fn cone_volume(self) -> f64 {
        let [a, b] = self.radii;
        PI * self.h * (a * a + a * b + b * b) / 3.0
    }

    fn rod_volume(self) -> f64 {
        PI * self.r * self.r * (self.at[1] - self.at[0]) * self.slant()
    }

    /// The rod's volume above the cone's base plane, its first end alone reaching under it.
    /// That end is a disc whose points stand at heights `z + m y`, `y` from `-r` to `r` along
    /// the disc's steepest direction, the rod rising by `d_z` a unit of its length: under the
    /// plane is the integral of `-(z + m y) / d_z` over the disc's part `y < -z / m`.
    fn rod_volume_above_base(self) -> f64 {
        use scx_num::fmath::{asin, cos};
        let ([d, n], r) = (self.axes(), self.r);
        let z = self.at[0] + self.out * r * n[2] * cos(self.w);
        let m = n[2].abs();
        if z >= m * r {
            return self.rod_volume();
        }
        let y = -z / m;
        let half = (r * r - y * y).sqrt();
        let part = r * r * (PI / 2.0 + asin(y / r)) + y * half;
        self.rod_volume() - (m * 2.0 / 3.0 * half * half * half - z * part) / d[2]
    }
}

/// The body's Full check has no finding, and leaves at most `ties` fin orders undecided, each
/// at a tangent tie, and nothing else.
fn clean_but_for(body: &Brep, ties: usize, tag: &str, doc: Document) {
    let found = full_check(body, doc);
    assert!(found.list.is_empty(), "{tag}: {found:?}");
    assert!(
        found.undecided.len() <= ties && found.undecided.iter().all(tangent_tie),
        "{tag}: {found:?}"
    );
}

/// A fin order undecided at a tangent tie.
fn tangent_tie(u: &scx_check::Undecided) -> bool {
    matches!(
        u,
        scx_check::Undecided::RadialOrder {
            why: scx_check::Why::Tangent,
            ..
        }
    )
}

#[test]
fn a_rod_turned_about_a_cone_ruling_its_seam_lies_on_builds_as_with_any_seam() {
    // PF3990: the rims' seam vertices lie on the ruling the pair touches along, so the
    // ruling's angle came out a rounding past an end of the rim's interval, and the touch across
    // the crescent stayed off the ruling: an arc from the seam to the crescent's middle lay on
    // the other wall, and the cone less the rod refused `ThinnerThanResolution` (slender cone)
    // or `NonManifold` (the turns towards the other side), the union outside `NonManifold`.
    // Closed forms: the rod wholly inside the cone, or wholly outside it. With either seam
    // turned away, both, and the whole turned and moved, the same.
    let doc = Document::default();
    let turns = [
        -1e-4_f64, -3e-5, -4.714e-6, -3e-6, 3e-6, 4.714e-6, 3e-5, 1e-4,
    ];
    for (seams, placed) in [
        ([0.0, 0.0], false),
        ([1.0, 0.0], false),
        ([0.0, 1.0], false),
        ([1.0, 1.0], false),
        ([0.0, 0.0], true),
    ] {
        for w in turns {
            // The slender cone's volumes are those of its unturned rod (PF3431's test).
            if !placed {
                let (cone, rod) = OnRuling {
                    w,
                    seams,
                    ..SLENDER
                }
                .bodies(doc);
                let want = [
                    built(2.732_880_500_167, 0),
                    built(2.025_139_131_720, 0),
                    built(0.590_236_752_394, 0),
                    built(0.117_504_616_054, 1),
                ];
                case(&format!("slender {w:e} {seams:?}"), &cone, &rod, want, doc);
            }
            let inside = OnRuling {
                w,
                seams,
                placed,
                ..WIDENING
            };
            let outside = OnRuling {
                out: 1.0,
                at: [-0.5, 5.5],
                ..inside
            };
            for (on, which, v) in [
                (inside, SUBTRACT, inside.cone_volume() - inside.rod_volume()),
                (outside, UNION, outside.cone_volume() + outside.rod_volume()),
            ] {
                let tag = format!("{which:?} {w:e} {seams:?} placed {placed}");
                let (cone, rod) = on.bodies(doc);
                let body = result(&cone, &rod, which, doc);
                let got = volume(&body);
                assert!((got - v).abs() <= 1e-9 * v, "{tag}: {got} against {v}");
                clean_but_for(&body, 1, &tag, doc);
            }
        }
    }
}

#[test]
fn a_cone_less_a_rod_on_its_ruling_holds_the_walls_in_their_order_past_the_crescent() {
    // PF3990: Full reads one tangent tie on these results' four-fin edge (the walls bend apart
    // too little over the edges' reach for its bound) and cannot say. Their order is proved
    // here from the two walls' own sections. In the plane square to the ruling at a radius `R`
    // of the cone (slope `k`, `s = sqrt(1 + k^2)`), `a` along the cone's outward normal and `b`
    // across, both through the ruling at `a = b = 0`:
    //   the cone  hypot(R + a / s, b) = R - k^2 a / s,
    //   the rod   (a + r cos w)^2 + (b + r sin w)^2 = r^2.
    // They cross at `b = 0` and once more, at the crescent's far edge, so past it the sign of
    // the rod less the cone holds. It is read each side of the ruling at twice the crescent's
    // widest chord, then out to half the rod's radius, at both ends of the edge and its
    // middle: the rod's wall stands inside the cone's on both sides, so the fins stand round
    // the edge as cone, rod on one side, then rod, cone on the other.
    let doc = Document::default();
    let one = |at, w| OnRuling { at, w, ..WIDENING };
    let three = |at, w| OnRuling { at, w, ..NARROWING };
    let (one0, one1, three0, three1) = ([0.25, 0.75], [2.0, 3.0], [0.3, 0.9], [2.4, 3.6]);
    for on in [
        one(one0, -3e-6),
        one(one0, -4.714e-6),
        one(one0, -3e-5),
        one(one1, -4.714e-6),
        three(three0, -1e-6),
        three(three0, -3e-6),
        three(three0, -4.714e-6),
        three(three1, -4.714e-6),
    ] {
        for w in [on.w, -on.w] {
            walls_in_order(OnRuling { w, ..on }, doc);
        }
    }
}

/// Cones a rod runs past both ends of and crosses twice: beside the shared ruling and round the
/// far side. The rod's radius, the cone's two and its height, and the volumes of the union,
/// the cone less the rod, the common part and the rod less the cone.
const FAR: [(f64, [f64; 2], f64, [f64; 4]); 2] = [
    (
        1.0,
        [1.0, 2.5],
        5.0,
        [
            54.343_730_616,
            34.664_216_478,
            16.386_664_143,
            3.292_849_995,
        ],
    ),
    (
        1.0,
        [4.0, 1.0],
        6.0,
        [
            136.286_514_130,
            110.997_181_098,
            20.949_710_353,
            4.339_622_679,
        ],
    ),
];
/// The turns of the rod about the ruling, either way.
const FAR_TURNS: [f64; 11] = [
    0.0, 1e-6, -1e-6, 3e-6, -3e-6, 4.714e-6, -4.714e-6, 3e-5, -3e-5, 1e-4, -1e-4,
];

/// The four results of a rod past both ends of a cone ([`FAR`]), in that order.
fn far_results(on: OnRuling, doc: Document) -> [Brep; 4] {
    let (cone, rod) = on.bodies(doc);
    [
        result(&cone, &rod, UNION, doc),
        result(&cone, &rod, SUBTRACT, doc),
        result(&cone, &rod, INTERSECT, doc),
        result(&rod, &cone, SUBTRACT, doc),
    ]
}

#[test]
fn a_slender_cone_and_a_rod_turned_further_about_their_ruling_build_every_operation() {
    // PF3990: the walls bend one way beside the ruling and part by the difference of their bends,
    // far under the resolution, where the sum of their sagittas passes it. The volumes are the
    // unturned rod's, as at the smaller turns.
    let doc = Document::default();
    let want = [
        built(2.732_880_500_167, 0),
        built(2.025_139_131_720, 0),
        built(0.590_236_752_394, 0),
        built(0.117_504_616_054, 1),
    ];
    for turn in [2e-4, 3e-4, 6e-4, 1.2e-3] {
        for w in [turn, -turn] {
            let (cone, rod) = OnRuling { w, ..SLENDER }.bodies(doc);
            case(&format!("slender {w:e}"), &cone, &rod, want, doc);
        }
    }
}

#[test]
fn a_rod_past_both_ends_of_a_cone_turned_about_its_ruling_builds_every_operation() {
    // PF3990: the rod leaves the cone through both ends and crosses its wall twice: across a
    // crescent of a few 1e-5 to 1e-3 beside the ruling, and once more round the cone. The pair's
    // section was traced whole, down the middle of the crescent, and the differences refused
    // (`ThinnerThanResolution`, `NonManifold`, a defect at 1e-6) while the union and the common
    // part built. Volumes: the unturned rod's, whose far crossing alone was built before, to the
    // part the turn moves (under 1e-7), the pin's the same; each turn's four add up.
    let doc = Document::default();
    for (r, radii, h, want) in FAR {
        for w in FAR_TURNS {
            for (seams, placed) in [
                ([0.0; 2], false),
                ([1.0, 2.0], false),
                ([0.0; 2], true),
                ([1.0, 2.0], true),
                ([2.0, 1.0], true),
            ] {
                // The seams the other way about only unturned: one of the two unions PF6786 alone
                // left undecided and PF6940 decides.
                if seams[0] > seams[1] && w != 0.0 {
                    continue;
                }
                let on = OnRuling {
                    radii,
                    h,
                    r,
                    out: -1.0,
                    at: [-0.1 * h, 1.1 * h],
                    w,
                    seams,
                    placed,
                };
                let got = far_results(on, doc);
                let tag = format!("{radii:?} {w:e} {seams:?} placed {placed}");
                for (body, want) in got.iter().zip(want) {
                    let v = volume(body);
                    let by = 2.0 * w * w + 2e-9;
                    assert!((v - want).abs() <= by, "{tag}: {v} against {want}");
                    clean_but_for(body, 1, &tag, doc);
                }
                let [u, a, i, b] = got.map(|x| volume(&x));
                assert!((u - a - i - b).abs() <= 1e-8, "{tag}: {u} {a} {i} {b}");
                assert!((a + i - on.cone_volume()).abs() <= 1e-8, "{tag}: {a} {i}");
            }
        }
    }
}

#[test]
fn a_slender_cone_and_a_rod_of_its_own_bend_past_both_ends_build_every_operation() {
    // PF6725: the rod's radius is the cone's bend across their ruling 0.01248 above the base. Over that
    // height the rod stands inside the cone beside the ruling, by at most 1.56e-4, and past it the
    // cone inside the rod; the crossing between the two is an ellipse through the ruling. The pair
    // was refused (`SsiPair`) after minutes. The two slivers of cone outside the rod are the
    // integral over the height of the area between the base circle and the rod's ellipse there
    // (Simpson's rule, 800 heights by 400 angles).
    //
    // Turned and moved to coordinates about 100 the same two bodies are stored 1e-14 off that pair,
    // whose crossing then runs 4e-5 off the ellipse: refused as before (scx-ssi's
    // `a_rod_of_the_cones_bend_is_two_curves_only_where_its_section_is_on_them`).
    //
    // With the seams turned off the ruling the frames' axes round by more than that pair can bear:
    // refused as before too.
    //
    // Full has no finding on any of them. It leaves one tangent tie, and the pairs of faces below: a
    // sliver's wall of the cone and one of the rod that meet along their edge to the node, a piece
    // of the pair the class does not answer (`SsiRefused`).
    let doc = Document::default();
    let sliver = 4.626_750_57e-7;
    let on = OnRuling {
        at: [-0.9, 9.9],
        ..SLENDER
    };
    let (cone, rod) = (on.cone_volume(), on.rod_volume());
    let want = [rod + sliver, sliver, cone - sliver, rod - cone + sliver];
    let refused: [&[[usize; 2]]; 4] = [&[[0, 7]], &[[0, 9], [4, 8]], &[[3, 8]], &[]];
    for (i, (body, want)) in far_results(on, doc).iter().zip(want).enumerate() {
        let v = volume(body);
        assert!((v - want).abs() <= 1e-11, "{i}: {v} against {want}");
        let found = full_check(body, doc);
        assert!(found.list.is_empty(), "{i}: {found:?}");
        let (ties, mut pairs): (Vec<_>, Vec<_>) =
            found.undecided.iter().partition(|u| tangent_tie(u));
        assert!(ties.len() <= 1, "{i}: {found:?}");
        for pair in refused[i] {
            let named = pairs.iter().position(|u| {
                matches!(u, scx_check::Undecided::SsiRefused { a, b, .. }
                    if [a.index(), b.index()] == *pair)
            });
            if let Some(at) = named {
                pairs.remove(at);
            }
        }
        assert!(pairs.is_empty(), "{i}: {found:?}");
    }
}

/// The four-fin edge of `on`'s cone less its rod holds its fins in the order its walls'
/// sections give, each wall with the material on the side it bounds.
fn walls_in_order(on: OnRuling, doc: Document) {
    use scx_num::vector3d::Vec3;
    use scx_nurbs::Approach;
    use scx_surface::Surface;
    let tag = format!("{:?} {:?} {:e}", on.radii, on.at, on.w);
    let (cone, rod) = on.bodies(doc);
    let body = result(&cone, &rod, SUBTRACT, doc);
    let v = on.cone_volume() - on.rod_volume_above_base();
    let got = volume(&body);
    assert!((got - v).abs() <= 1e-9 * v, "{tag}: {got} against {v}");
    clean_but_for(&body, 1, &tag, doc);

    // The walls' sections past the crescent.
    let (k, s, r) = (on.slope(), on.slant(), on.r);
    let (sw, cw) = (scx_num::fmath::sin(on.w), scx_num::fmath::cos(on.w));
    let wall = |of: &Brep| {
        of.faces()
            .find(|f| !matches!(f.surface(), Surface::Plane(_)))
            .unwrap()
            .id()
    };
    let faces = [
        cone.face(wall(&cone)).unwrap(),
        rod.face(wall(&rod)).unwrap(),
    ];
    let reach = crate::geom::Operands { a: &cone, b: &rod }.coincidence(None, None);
    let wide = crate::crescent::read(faces, reach).unwrap().wide.mm();
    for z in [on.at[0], on.at[0].midpoint(on.at[1]), on.at[1]] {
        let big = on.radii[0] + k * z;
        let mut b = 2.0 * wide.max(reach);
        while b < 0.5 * r {
            for b in [b, -b] {
                let half = big * (1.0 + k * k);
                let c = -s * b * b / (half + (half * half - (1.0 - k * k * k * k) * b * b).sqrt());
                let q = -(b * b + 2.0 * r * b * sw)
                    / (r * cw + (r * r - (b + r * sw) * (b + r * sw)).sqrt());
                assert!(
                    q < c - 1e-3 * b * b,
                    "{tag}: rod {q:e} on cone {c:e} at {b:e}"
                );
            }
            b *= 2.0;
        }
    }

    // The fins, each by its wall and the side of the ruling it leaves on.
    let fours: Vec<_> = body.edges().filter(|e| e.fins().len() == 4).collect();
    let [edge] = fours.as_slice() else {
        panic!("{tag}: {} edges of four fins", fours.len());
    };
    let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
        panic!("{tag}: no curve");
    };
    let mid = curve.point(interval.mid());
    let tangent = curve
        .tangent_dir(interval.mid(), Approach::Above)
        .unwrap()
        .as_vec();
    let fins: Vec<(bool, bool)> = edge
        .fins()
        .map(|fin| {
            let surface = body.face(fin.face).unwrap().surface();
            let (uv, on_cone) = match surface {
                Surface::Cone(c) => (c.invert(mid, None).foot().at, true),
                Surface::Cylinder(c) => (c.invert(mid, None).foot().at, false),
                other => panic!("{tag}: {other:?}"),
            };
            let n = surface.normal(uv, [Approach::Above; 2]).unwrap().as_vec();
            let into = n.cross(tangent) * fin.sense.sign();
            assert!(into.dot(Vec3::Y).abs() > 0.9, "{tag}: {into:?}");
            (on_cone, into.dot(Vec3::Y) > 0.0)
        })
        .collect();
    // From the cone's fin on the +y side, either way round (the other way round the same order
    // read from the other end of the edge).
    let start = fins.iter().position(|&f| f == (true, true)).unwrap();
    let round: Vec<_> = (0..4).map(|i| fins[(start + i) % 4]).collect();
    let want = [(true, true), (false, true), (false, false), (true, false)];
    let back = [want[0], want[3], want[2], want[1]];
    assert!(round == want || round == back, "{tag}: {round:?}");
}

#[test]
fn a_crescent_left_out_along_a_ruling_is_recorded_once_wherever_the_seams_lie() {
    // PF3990: the rod r 3 past both ends of the cone r 4 to 3.4 over 6, on its inner side,
    // turned about their ruling: a crescent of it under 3e-10 thick stands out of the cone.
    // The rod less the cone leaves it out. With both seams on the ruling stage 4 keeps no
    // section there, and the crescent went without a warning; it is named and recorded once,
    // as with one seam elsewhere or both. The unturned rod touches the cone along the ruling
    // and nothing is left out.
    let doc = Document::default();
    let opened = scx_brep::op::Removal::Opened;
    for w in [-4.714e-6, -3e-6, 3e-6, 4.714e-6, 0.0] {
        for seams in [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0]] {
            let (cone, rod) = OnRuling {
                at: [-0.6, 6.6],
                w,
                seams,
                ..NARROWING
            }
            .bodies(doc);
            let done = super::whole::op(&rod, &cone, SUBTRACT, doc).unwrap();
            let want = usize::from(w != 0.0);
            let removed = done.body.removed();
            let tag = format!("{w:e} {seams:?}");
            assert_eq!(removed.len(), want, "{tag}: {removed:?}");
            assert!(
                removed.iter().all(|r| r.how == opened),
                "{tag}: {removed:?}"
            );
            // Each warning names another piece of the two walls.
            let warned: std::collections::BTreeSet<_> = done
                .report
                .warnings
                .iter()
                .filter(|x| x.kind == scx_brep::op::WarningKind::FeatureRemoved { how: opened })
                .map(|x| format!("{:?}", x.entity))
                .collect();
            assert_eq!(!warned.is_empty(), want == 1, "{tag}: {warned:?}");
            assert_eq!(done.body.faces().count(), 6, "{tag}: {warned:?}");
            assert_eq!(done.report.warnings.len(), warned.len(), "{tag}: twice");
        }
    }
}

#[test]
fn stretches_of_a_shared_ruling_are_joined_where_they_meet_and_kept_apart_where_not() {
    // PF3990: the pieces of one generator, a tangent section or either operand's seam: two
    // copies of one stretch are one, pieces end to end are one, and a piece past a gap wider
    // than the coincidence is its own, whichever kind the others are.
    use crate::crescent::joined;
    let runs = |v: &[[f64; 2]]| {
        joined(v.to_vec(), 1e-5)
            .iter()
            .map(|t| [t.min(), t.max()])
            .collect::<Vec<_>>()
    };
    assert_eq!(runs(&[[1.0, 2.0], [1.0, 2.0]]), [[1.0, 2.0]]);
    assert_eq!(runs(&[[2.0, 3.0], [1.0, 2.0 - 1e-6]]), [[1.0, 3.0]]);
    assert_eq!(
        runs(&[[4.0, 5.0], [1.0, 2.0], [1.5, 1.75]]),
        [[1.0, 2.0], [4.0, 5.0]]
    );
    assert_eq!(runs(&[[1.0, 2.0], [2.0 + 2e-5, 3.0]]).len(), 2);
}

#[test]
fn a_rims_touch_goes_to_the_ruling_only_where_the_rim_reaches_it() {
    // PF3990: the touch across a crescent, found beside the ruling, is placed where the ruling
    // meets the rim: at the turn of its angle inside the edge's interval, whichever end of a
    // full turn the ruling's angle comes out at; at the end of a rim split there, only where
    // that end is a vertex of an edge on the ruling and the ruling runs through it to the
    // rounding; nowhere where the rim is cut short of it, however little: 5e-6 rad on a circle of radius 1 (inside the 1e-5 coincidence), and
    // 1e-9.
    use scx_num::extent1d::Extent1d;
    use scx_surface::Surface;
    let (doc, tau) = (Document::default(), std::f64::consts::TAU);
    for (w, placed, r) in [
        (3e-5, false, 1.0),
        (-3e-5, false, 1.0),
        (3e-5, true, 1.0),
        (-3e-5, true, 1.0),
        (3e-5, false, 0.5),
    ] {
        let on = OnRuling {
            r,
            w,
            placed,
            ..WIDENING
        };
        let (cone, rod) = on.bodies(doc);
        let wall = |of: &Brep| {
            of.faces()
                .find(|f| !matches!(f.surface(), Surface::Plane(_)))
                .unwrap()
                .id()
        };
        let faces = [
            cone.face(wall(&cone)).unwrap(),
            rod.face(wall(&rod)).unwrap(),
        ];
        let reach = 1e-5;
        let line = crate::crescent::read(faces, reach).unwrap();
        let mut rims = 0;
        for ed in rod.edges() {
            let scx_brep::EdgeShape::Curve { curve, .. } = ed.shape() else {
                continue;
            };
            let scx_curve::Curve::Circle(c) = curve else {
                continue;
            };
            rims += 1;
            for c in [*c, c.reversed()] {
                let ending = |lo: f64, hi: f64, ends: [bool; 2], t: f64| {
                    let t0 = Extent1d::new(lo, hi).unwrap();
                    crate::crescent::on_rim(&line, &c, (t0, ends), t, reach)
                };
                let on_rim = |lo: f64, hi: f64, t: f64| ending(lo, hi, [true; 2], t);
                let tag = format!("{w:e} {placed} {r}");
                // The rod's seam is on the ruling: the circle's angle there is 0.
                for t in [2e-5, tau - 2e-5] {
                    let at = on_rim(0.0, tau, t).unwrap_or_else(|| panic!("{tag}: none at {t}"));
                    assert!(at.min(tau - at) < 1e-12, "{tag}: {at:e}");
                }
                let at = on_rim(-1.0, tau - 1.0, 2e-5).unwrap();
                assert!(at.abs() < 1e-12, "{tag}: {at:e}");
                // Split at the seam: either half holds it at its end.
                let at = on_rim(0.0, 3.0, 2e-5).unwrap();
                assert!(at.abs() < 1e-12, "{tag}: {at:e}");
                let at = on_rim(3.0, tau, tau - 2e-5).unwrap();
                assert!((at - tau).abs() < 1e-12, "{tag}: {at:e}");
                for short in [5e-6, 1e-7, 1e-9] {
                    assert_eq!(on_rim(short, 3.0, 2e-5), None, "{tag}: {short:e}");
                    assert_eq!(
                        on_rim(3.0, tau - short, tau - 2e-5),
                        None,
                        "{tag}: {short:e}"
                    );
                    assert_eq!(on_rim(short, tau - short, 2e-5), None, "{tag}: {short:e}");
                    // Past the ruling, it is met inside.
                    let at = on_rim(-short, 3.0, 2e-5).unwrap();
                    assert!(at.abs() < 1e-12, "{tag}: {at:e}");
                }
                // A touch off the crescent stays where it was found.
                assert_eq!(on_rim(0.0, tau, 1.0), None, "{tag}");
            }
        }
        assert_eq!(rims, 2);
    }
}

#[test]
fn a_rim_short_of_the_ruling_stays_short_wherever_it_stands() {
    // PF3990 (a review's control): a circle of radius 1 square to `z`, the ruling along `z`
    // through its angle 0 from 10 under it, the rim cut 1e-7 short of it. A billion up `z` a
    // coordinate there is held to 1e-7, but not the ones across, and the rim is as short as at
    // the origin. A rim that ends on it does at both places, where an edge on the ruling ends
    // there. Either way round the circle.
    use scx_num::certified::gamma;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    let tau = std::f64::consts::TAU;
    for up in [0.0, 1e9] {
        let f = Frame::new(
            Point3::new(0.0, 0.0, up),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let c = scx_curve::Circle::new(f, Length::from_mm(1.0), Sense::Forward).unwrap();
        let line = scx_ssi::analytic::SharedGenerator {
            apex: Point3::new(1.0, 0.0, up - 10.0),
            d: Vec3::new(0.0, 0.0, 1.0),
            wide: Length::from_mm(1e-5),
            off: [gamma(8), 0.0, gamma(8) * up],
            turn: gamma(32),
        };
        for c in [c, c.reversed()] {
            let on_rim = |lo: f64, hi: f64, ends: [bool; 2], t: f64| {
                let t0 = Extent1d::new(lo, hi).unwrap();
                crate::crescent::on_rim(&line, &c, (t0, ends), t, 1e-5)
            };
            let both = [true; 2];
            assert_eq!(on_rim(1e-7, 3.0, both, 5e-6), None, "{up:e}");
            let hi = tau - 1e-7;
            assert_eq!(on_rim(3.0, hi, both, tau - 5e-6), None, "{up:e}");
            assert_eq!(on_rim(0.0, 3.0, both, 5e-6), Some(0.0), "{up:e}");
            // A hair past the ruling, to the rounding: the end, where its vertex is the
            // ruling's, else none.
            assert_eq!(
                on_rim(1e-17, 3.0, [true, false], 5e-6),
                Some(1e-17),
                "{up:e}"
            );
            assert_eq!(on_rim(1e-17, 3.0, [false, true], 5e-6), None, "{up:e}");
        }
    }
}

#[test]
fn a_rod_split_at_the_ruling_touches_there_and_one_split_short_of_it_does_not() {
    // PF3990: a rod cut along its axis through the ruling, its rims ending on the edge that lies
    // there: the rim's touch across the crescent goes to that end, either way round and on
    // the side the crescent lies on (it lies on one side of the ruling, the other with the turn
    // the other way; the part of the rod on the ruling's other side crosses the cone there and
    // has none). Cut 1e-7 rad short (its edge inside the coincidence of the ruling, not on it)
    // the end is not the ruling's.
    use scx_brep::EdgeShape;
    use scx_surface::Surface;
    let doc = Document::default();
    let reach = 1e-5;
    let mut sides = Vec::new();
    for (w, placed) in [(3e-5, false), (-3e-5, false), (3e-5, true), (-3e-5, true)] {
        let on = OnRuling {
            w,
            placed,
            ..WIDENING
        };
        let (cone, _) = on.bodies(doc);
        let wall = |of: &Brep| {
            of.faces()
                .find(|f| !matches!(f.surface(), Surface::Plane(_)))
                .unwrap()
                .id()
        };
        let mut beside = Vec::new();
        for (turn, held) in [
            ([0.0, 2.0], true),
            ([-2.0, 0.0], true),
            ([1e-7, 2.0], false),
            ([-2.0, -1e-7], false),
        ] {
            let tag = format!("{w:e} {placed} {turn:?}");
            let rod = on.part_of_rod(turn, doc);
            let own = rod.face(wall(&rod)).unwrap();
            if held {
                let body = result(&cone, &rod, SUBTRACT, doc);
                let turned = turn[1] - turn[0];
                let part = (turned - scx_num::fmath::sin(turned)) / (2.0 * PI);
                let (got, v) = (volume(&body), on.cone_volume() - part * on.rod_volume());
                assert!((got - v).abs() <= 1e-9 * v, "{tag}: {got} against {v}");
            }
            let line = crate::crescent::read([cone.face(wall(&cone)).unwrap(), own], reach);
            let Some(line) = line else {
                continue;
            };
            beside.push(turn[0] < 0.0);
            let mut rims = 0;
            for ed in rod.edges() {
                if !ed.fins().any(|f| f.face == own.id()) {
                    continue;
                }
                let EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(c),
                    interval,
                } = ed.shape()
                else {
                    continue;
                };
                rims += 1;
                let ends = crate::crescent::ends_on(&line, own, ed, reach);
                assert_eq!(ends.iter().filter(|&&e| e).count(), 1, "{tag}: {ends:?}");
                let (end, into) = if ends[0] {
                    (interval.min(), 2e-5)
                } else {
                    (interval.max(), -2e-5)
                };
                let at = crate::crescent::on_rim(&line, c, (*interval, ends), end + into, reach);
                if held {
                    let at = at.unwrap_or_else(|| panic!("{tag}: no touch"));
                    assert!((at - end).abs() < 1e-12, "{tag}: {at} for {end}");
                } else {
                    assert_eq!(at, None, "{tag}");
                }
            }
            assert_eq!(rims, 2, "{tag}");
        }
        let [one, two] = beside[..] else {
            panic!("{w:e} {placed}: {beside:?}");
        };
        assert_eq!(one, two, "{w:e} {placed}");
        sides.push((w > 0.0) == one);
    }
    sides.dedup();
    assert_eq!(sides.len(), 1);
}

#[test]
fn a_rim_recorded_wider_than_the_resolution_reads_the_ruling_as_the_pair_does() {
    // PF3990: stage 2 reads the crescent at the accuracy stage 4 reads the pair at. One rim of
    // the rod recorded 2e-5 (its place unchanged) leaves the cone less the rod its closed form.
    use std::sync::Arc;
    let doc = Document::default();
    for w in [-3e-5, 3e-5] {
        let on = OnRuling { w, ..WIDENING };
        let (cone, rod) = on.bodies(doc);
        let rim = rod
            .edges()
            .find(|e| {
                matches!(e.shape(), scx_brep::EdgeShape::Curve { curve, .. }
                    if matches!(curve, scx_curve::Curve::Circle(_)))
            })
            .unwrap()
            .id();
        let mut d = rod.edit();
        d.edge_mut(rim).unwrap().accuracy = Some(Arc::new(scx_num::cert::Recorded {
            acc: scx_num::units::Accuracy::new(scx_num::units::Length::from_mm(2e-5)).unwrap(),
            basis: scx_num::cert::Basis::Measured,
        }));
        let rod = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let body = result(&cone, &rod, SUBTRACT, doc);
        let (got, v) = (volume(&body), on.cone_volume() - on.rod_volume());
        assert!((got - v).abs() <= 1e-9 * v, "{w:e}: {got} against {v}");
    }
}

#[test]
fn a_rod_leaving_a_long_cone_by_more_than_the_resolution_is_not_read_as_a_touch() {
    // The review's control: the cone 840 - 0.2 z over [0, 2400], the rod r 400 along its
    // ruling from z 200 to 2300 on the inner side, turned by 5e-5. At z 200 the rod's arc
    // out of the cone is under the resolution, 7.6e-6; at z 2200 it stands 2.573e-5 out, 1 mm
    // off the ruling. The pair is no touch along the ruling, and the rod less the cone never
    // comes back without the piece that stands out: it refuses, as before.
    let doc = Document::default();
    let on = OnRuling {
        radii: [840.0, 360.0],
        h: 2400.0,
        r: 400.0,
        out: -1.0,
        at: [200.0, 2300.0],
        w: 5e-5,
        seams: [0.0; 2],
        placed: false,
    };
    let (cone, rod) = on.bodies(doc);
    let wall = |of: &Brep| {
        of.faces()
            .find(|f| !matches!(f.surface(), Surface::Plane(_)))
            .unwrap()
            .id()
    };
    let faces = [
        cone.face(wall(&cone)).unwrap(),
        rod.face(wall(&rod)).unwrap(),
    ];
    let reach = crate::geom::Operands { a: &cone, b: &rod }.coincidence(None, None);
    assert_eq!(crate::crescent::read(faces, reach), None);
    assert!(super::whole::op(&rod, &cone, SUBTRACT, doc).is_err());
}

/// The cone r 2 to 2.8 over 4 about z (widening) and a rod of radius `2.04 sqrt(1.04)` along
/// its ruling from height 0.2, `0.4 sqrt(1.04)` slant long (to height 0.6), its axis on the
/// cone's inner side turned about the ruling by `w` towards y: the rod's curvature across the
/// ruling is the cone's at its start (it osculates there) and more above it.
fn rod_osculating_a_widening_cone(w: f64, doc: Document) -> (Brep, Brep) {
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let radii = [Length::from_mm(2.0), Length::from_mm(2.8)];
    let cone = scx_testkit::bodies::made::cone(&f, radii, Length::from_mm(4.0), &doc)
        .unwrap()
        .body;
    let s = 1.04f64.sqrt();
    let (d, n) = ([0.2 / s, 0.0, 1.0 / s], [1.0 / s, 0.0, -0.2 / s]);
    let (sw, cw) = (scx_num::fmath::sin(w), scx_num::fmath::cos(w));
    let side = [n[0] * cw, sw, n[2] * cw];
    let r = 2.04 * s;
    let o = [2.04 - r * side[0], -r * side[1], 0.2 - r * side[2]];
    let x = [
        side[1] * d[2] - side[2] * d[1],
        side[2] * d[0] - side[0] * d[2],
        side[0] * d[1] - side[1] * d[0],
    ];
    (cone, cyl(o, d, x, r, 0.4 * s, doc))
}

#[test]
fn a_rod_osculating_a_widening_cone_from_within_turned_about_its_ruling_stays_a_touch() {
    // PF3431 fix round (rod-cross-review-1): turned by 1e-7 to 2e-6 the rod lies within
    // PF3335's turn bound of one lying on the cone's inner side, touching it only along the
    // ruling, so the crescent between it and the cone is under the slack wherever their own
    // rest runs. That rest runs far off the ruling near the rod's start (the curvatures equal
    // there), past what the crescent bound (the two sagittas added) allows, and read as a
    // crossing the pair refused `SsiPair` in all four operations, where main builds three.
    // The union is the cone, the intersection the rod (closed forms), the rod less the cone
    // empty, Full clean; the cone less the rod, which main refused `NonManifold`, is the
    // cone less the rod, Full clean but for the tangent radial order along the ruling.
    let doc = Document::default();
    let s = 1.04f64.sqrt();
    let vcone = PI * 4.0 / 3.0 * (4.0 + 2.0 * 2.8 + 2.8 * 2.8);
    let vrod = PI * 2.04 * 2.04 * 1.04 * 0.4 * s;
    for w in [1e-7, -1e-7, 2e-6, -2e-6] {
        let (cone, rod) = rod_osculating_a_widening_cone(w, doc);
        for (x, y, which, want) in [
            (&cone, &rod, UNION, vcone),
            (&cone, &rod, SUBTRACT, vcone - vrod),
            (&cone, &rod, INTERSECT, vrod),
            (&rod, &cone, SUBTRACT, 0.0),
        ] {
            let body = result(x, y, which, doc);
            if want == 0.0 {
                assert_eq!(body.faces().count(), 0, "{w} {which:?}: empty");
                continue;
            }
            let got = volume(&body);
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "{w} {which:?}: {got} against {want}"
            );
            let found = full_check(&body, doc);
            assert!(found.list.is_empty(), "{w} {which:?}: {found:?}");
            assert!(
                found.undecided.iter().all(|u| matches!(
                    u,
                    scx_check::Undecided::RadialOrder {
                        why: scx_check::Why::Tangent,
                        ..
                    }
                )),
                "{w} {which:?}: {found:?}"
            );
        }
    }
}

/// The radius-1 rod of [`cylinder_on_a_cone_ruling`]'s cone lying on the cone's seam ruling,
/// the one through `(4, 0, 0)` where the cone's face starts and ends (`u = 0`), from `from`
/// along it for `len`, its axis turned about the ruling by `w` (from the cone's outward
/// normal there towards `y`).
fn rod_turned_on_the_cone_seam(from: f64, len: f64, w: f64, doc: Document) -> Brep {
    let s5 = 5.0f64.sqrt();
    let (d, n) = ([-1.0 / s5, 0.0, 2.0 / s5], [2.0 / s5, 0.0, 1.0 / s5]);
    let (sw, cw) = (scx_num::fmath::sin(w), scx_num::fmath::cos(w));
    let o = [4.0 + from * d[0] + n[0] * cw, sw, from * d[2] + n[2] * cw];
    cyl(o, d, Y, 1.0, len, doc)
}

#[test]
fn a_rod_turned_about_the_cone_seam_ruling_builds_every_operation() {
    // PF3430: the rods of `a_rod_turned_further_about_a_cone_ruling_touches_across_the_crescent`
    // on the cone's seam ruling instead, so the touch line is the seam of the cone's face and
    // the crescent beside it lies across the seam, on both ends of the face's `u`. Before,
    // turned by about 6.2e-6 to 1e-5 either way (lengths 3, 2, 1.5), every operation was
    // `Defect(Loops)`: past the PF3390 slack the pair was traced, and the traced rest of the
    // quartic, within a zone of the seam, wrote the cone face's loop across it. PF3410's band
    // reading (the crescent touch) answers these pairs by the ruling alone, so the seam needs
    // nothing more. Every operation builds its closed form (the cone 42 pi, the rod `len pi`,
    // the intersection empty), Full clean. The pin builds them all valid but the union at
    // 1e-4 (a refusal).
    let doc = Document::default();
    let vcone = 42.0 * PI;
    let cone = cylinder_on_a_cone_ruling(doc).0;
    for (from, len) in [(1.5, 3.0), (0.2, 2.0), (4.0, 1.5)] {
        for w in [0.0, 1e-9, 1e-6, 7e-6, 8e-6, 1e-5, 1e-4, -7e-6, -1e-5] {
            let rod = rod_turned_on_the_cone_seam(from, len, w, doc);
            let vrod = len * PI;
            let want = [
                built(vcone + vrod, 1),
                built(vcone, 0),
                built(0.0, 0),
                built(vrod, 0),
            ];
            let tag = format!("seam rod {from} {len} turned {w:e}");
            case(&tag, &cone, &rod, want, doc);
            for which in [UNION, SUBTRACT] {
                for (x, y) in [(&cone, &rod), (&rod, &cone)] {
                    let found = full_check(&result(x, y, which, doc), doc);
                    assert!(found.list.is_empty(), "{tag} {which:?}: {found:?}");
                    assert!(found.undecided.is_empty(), "{tag} {which:?}: {found:?}");
                }
            }
        }
    }
}

/// The union of two bodies that only touch: their volumes added and Full clean, or refused as no
/// body here can hold it ([`a_touch_that_steps_to_another_edge_is_never_joined_wrongly`]).
fn right_or_not_manifold(a: &Brep, b: &Brep, tag: &str, doc: Document) {
    let sum = volume(a) + volume(b);
    for (order, x, y) in [("ab", a, b), ("ba", b, a)] {
        let tag = format!("{tag} {order}");
        match super::whole::op(x, y, UNION, doc) {
            Ok(done) => {
                let got = volume(&done.body);
                assert!((got - sum).abs() <= 1e-9 * sum, "{tag}: {got} {sum}");
                clean_but_for(&done.body, 0, &tag, doc);
            }
            Err(e) => assert!(
                matches!(
                    e,
                    crate::BooleanError::Unsupported(crate::BooleanUnsupported::NonManifold { .. })
                ),
                "{tag}: {e:?}"
            ),
        }
    }
}

/// The two walls of `ops`, the generator they touch beside, and the closed form's pieces.
fn beside(
    ops: crate::geom::Operands<'_>,
) -> (
    [scx_brep::FaceId; 2],
    scx_ssi::analytic::SharedGenerator,
    Vec<scx_ssi::analytic::IntersectionCurve>,
) {
    use scx_ssi::analytic::{Intersection, SharedCrescent};
    use scx_surface::Closed;
    let ids = walls(ops);
    let faces = [ops.a.face(ids[0]).unwrap(), ops.b.face(ids[1]).unwrap()];
    let reach = ops.coincidence(None, None);
    let Some(SharedCrescent::Beside(line)) = crate::crescent::touch(faces, reach) else {
        panic!("not beside");
    };
    let none = scx_num::units::Accuracy::ZERO;
    let Closed::Solved(Intersection::Pieces { curves, .. }) = scx_ssi::analytic::intersect(
        faces[0].surface(),
        &faces[0].uv_box().unwrap(),
        faces[1].surface(),
        &faces[1].uv_box().unwrap(),
        [none, none],
        ops.a.resolution(),
    ) else {
        panic!("no pieces");
    };
    (ids, line, curves)
}

/// The heights of what the selection leaves of `curves`, in order.
fn left_of(
    ops: crate::geom::Operands<'_>,
    found: &crate::boolean::Interference,
    (ids, line): ([scx_brep::FaceId; 2], &scx_ssi::analytic::SharedGenerator),
    curves: Vec<scx_ssi::analytic::IntersectionCurve>,
) -> Vec<[f64; 2]> {
    use scx_ssi::analytic::Intersection;
    use scx_surface::Closed;
    let points = Vec::new();
    let closed = Closed::Solved(Intersection::Pieces { curves, points });
    let mut out: Vec<[f64; 2]> = match crate::faceface::uncarried_of(ops, found, ids, line, closed)
    {
        Closed::Solved(Intersection::Empty) => Vec::new(),
        Closed::Solved(Intersection::Pieces { curves, .. }) => curves
            .iter()
            .map(|c| {
                let [p, q] = [c.span.min(), c.span.max()].map(|t| c.curve.point(t).z);
                [p.min(q), p.max(q)]
            })
            .collect(),
        other => panic!("{other:?}"),
    };
    out.sort_by(|p, q| p[0].total_cmp(&q[0]));
    out
}

#[test]
fn a_leaning_side_shows_no_more_than_the_other_face_holds_of_it() {
    // PF6944: the rod is cut off by the plane leaning outward across the crescent, and the cone
    // stops at a height between where that side meets the cone's edge, 1e-3 off the ruling, and the
    // walls' other crossing, 1.47e-3 off it. The side is in contact up to the cone's end, and the
    // cone's end from there to the crossing. Three edges in a chain, all of the section beside
    // them. Where stage 2's corner of the two sides is not known, nothing shows that the
    // leaning one ends there: the section past the cone's edge stays.
    use crate::contact::On;
    use crate::geom::{Operands, Side};
    use scx_num::budget::{Budget, Stop};
    let doc = Document::default();
    let cone = cylinder_on_a_cone_ruling(doc).0;
    let rise = 2.0 / 5.0f64.sqrt();
    for (w, lean) in [(1e-3, -0.7), (-1e-3, 0.7)] {
        let tag = format!("{w:e}");
        let rod = rod_turned_on_a_cone_ruling(1.5, 3.0, w, doc);
        let short = cut_off_leaning(&rod, lean, doc);
        let part = cut_beside_the_ruling(&cone, 1e-3, w, ALL, doc);
        let [corner, top] = [1e-3, 1.23e-3].map(|x| (3.0 + 0.7 * x) * rise);
        let over = cuboid([-20.0, -20.0, top], [20.0, 20.0, 20.0], doc);
        let low = super::whole::op(&part, &over, SUBTRACT, doc).unwrap().body;
        right_or_not_manifold(&low, &short, &tag, doc);
        for (a, b, cone_side) in [(&low, &short, Side::A), (&short, &low, Side::B)] {
            let ops = Operands { a, b };
            let mut found =
                crate::boolean::interfere(ops, &mut Budget::unlimited(), &Stop::new()).unwrap();
            let (ids, line, curves) = beside(ops);
            let left = left_of(ops, &found, (ids, &line), curves.clone());
            assert!(left.is_empty(), "{tag}: {left:?}");
            // The corner on the leaning side and the cone's end is no longer on the cone's.
            let mut gone = 0;
            for p in &mut found.points {
                let edge = |o: &On| matches!(o, On::Edge { .. } | On::Vertex(_));
                if (p.at.z - top).abs() <= 2e-5
                    && p.at.x.abs() < 1.4e-3
                    && p.on.iter().all(|on| on.iter().any(edge))
                {
                    p.on[usize::from(cone_side == Side::B)].clear();
                    gone += 1;
                }
            }
            assert_eq!(gone, 1, "{tag}");
            let left = left_of(ops, &found, (ids, &line), curves);
            assert!(
                left.len() == 1
                    && (left[0][0] - corner).abs() <= 2e-5
                    && (left[0][1] - top).abs() <= 2e-5,
                "{tag}: {left:?} {corner} {top}"
            );
        }
    }
}

#[test]
fn a_short_stretch_beside_a_rim_no_contact_accounts_for_is_kept() {
    // PF6944: the cone cut away over the middle, the rod's end 4.02 up. A stretch of the section
    // under twice the coincidence long, 2e-6 below the rod's rim, inside both walls, with no edge
    // known to run beside it: too near the rim to be placed, and not lost for that, however short.
    // As long a stretch past the step at 2.2, where the edge below it ends at the cone's side the
    // section leaves by, is one place with that end.
    use crate::geom::Operands;
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    let doc = Document::default();
    let cone = cylinder_on_a_cone_ruling(doc).0;
    let hi = beside_the_cone(1.5, 3.0)[1];
    for w in [1e-3, -1e-3] {
        let rod = rod_turned_on_a_cone_ruling(1.5, 3.0, w, doc);
        let part = cut_beside_the_ruling(&cone, 1e-3, w, ALL, doc);
        let split = cut_beside_the_ruling(&part, 1.0, w, MIDDLE, doc);
        for (a, b) in [(&split, &rod), (&rod, &split)] {
            let ops = Operands { a, b };
            let found =
                || crate::boolean::interfere(ops, &mut Budget::unlimited(), &Stop::new()).unwrap();
            let (ids, line, curves) = beside(ops);
            let piece = |[lo, hi]: [f64; 2]| {
                let c = curves
                    .iter()
                    .find(|c| {
                        let [p, q] = [c.span.min(), c.span.max()].map(|t| c.curve.point(t).z);
                        p.min(q) <= lo && p.max(q) >= hi
                    })
                    .unwrap();
                let place = |z: f64| {
                    let (mut s, mut t) = (c.span.min(), c.span.max());
                    let up = c.curve.point(s).z < c.curve.point(t).z;
                    for _ in 0..200 {
                        let m = 0.5 * (s + t);
                        if (c.curve.point(m).z < z) == up {
                            s = m;
                        } else {
                            t = m;
                        }
                    }
                    s
                };
                let (s, t) = (place(lo), place(hi));
                let mut c = c.clone();
                c.span = Extent1d::new(s.min(t), s.max(t)).unwrap();
                vec![c]
            };
            // The upper edge's own contact taken away; the lower one's stays.
            let mut lower = found();
            lower.spans.retain(|s| {
                let body = ops.of(s.side);
                let scx_brep::EdgeShape::Curve { curve, .. } = body.edge(s.edge).unwrap().shape()
                else {
                    return true;
                };
                let [p, q] = [s.t.min(), s.t.max()].map(|t| curve.point(t).z);
                (p - q).abs() < 0.5 || p.min(q) < MIDDLE[0] - 0.1
            });
            for long in [5e-6, 1.5e-5] {
                let at = [hi - 2e-6 - long, hi - 2e-6];
                let left = left_of(ops, &lower, (ids, &line), piece(at));
                assert!(
                    left.len() == 1
                        && (left[0][0] - at[0]).abs() <= 1e-9
                        && (left[0][1] - at[1]).abs() <= 1e-9,
                    "{w:e} {long:e}: {left:?} {at:?}"
                );
                let step = [MIDDLE[0], MIDDLE[0] + long];
                let left = left_of(ops, &found(), (ids, &line), piece(step));
                assert!(left.is_empty(), "{w:e} {long:e}: {left:?}");
            }
        }
    }
}
