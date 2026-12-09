// Written for solidcorex. Apache-2.0.
//! Open shells whose features' grown walls break through the body's own offset (row `PF1485`,
//! the feature split of `scx_offset::features` taken to open shells and to holes through two
//! faces).
//!
//! **The plate** (rig `shell/cov-shell-plate-with-a-hole-through-its-arc-side`): a 42.5 x 20
//! profile closed by a half-round side r 10 about `(0, 10)`, 27.5 tall, with a blind hole r 5
//! drilled along x through the arc side at `y = z = 12.5`, its floor at `x = 7.5`. Shelled 2
//! open at `x = 42.5`, the hole's wall grown to r 7 passes the arc side moved in to r 8. Closed
//! form (the case's): the body, `42.5 20 27.5 + pi 10^2 / 2 27.5` less the hole
//! `int 2 sqrt(25 - (y - 12.5)^2) (7.5 + sqrt(100 - (y - 10)^2)) dy`, less the sharp cavity,
//! `(42.5 16 + pi 8^2 / 2) 23.5` less the hole grown where it lies in it,
//! `int_{5.5}^{18} 2 sqrt(49 - (y - 12.5)^2) (9.5 + sqrt(64 - (y - 10)^2)) dy`; both integrals
//! by tanh-sinh quadrature split at their kinks, to 1e-15: material 10400.212373846496.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The plane face of `b` at `x = at`.
fn flat_x(b: &Brep, at: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            scx_surface::Surface::Plane(s) => {
                s.frame()
                    .z()
                    .as_vec()
                    .cross(Vec3::new(1.0, 0.0, 0.0))
                    .length()
                    < 1e-12
                    && (s.frame().origin().x - at).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

/// The plate, its drill `length` long from `x = -11` (18.5: the blind hole to `x = 7.5`).
fn plate(length: f64) -> Brep {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment, Sense};
    let p = Point2::new;
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(42.5, 0.0)),
        Segment::line(p(42.5, 0.0), p(42.5, 20.0)),
        Segment::line(p(42.5, 20.0), p(0.0, 20.0)),
        Segment::arc(p(0.0, 10.0), p(0.0, 20.0), p(0.0, 0.0), Sense::Forward),
    ];
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let up = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = scx_make::extrude(
        &region,
        &up,
        scx_make::Span::new(mm(0.0), mm(27.5)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    // The drill starts clear of the arc (its leftmost point is x = -10).
    let along_x = Frame::new(
        Point3::new(-11.0, 12.5, 12.5),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let drill = with_cx(|cx| scx_make::cylinder(&along_x, mm(5.0), mm(length), cx))
        .unwrap()
        .body;
    with_cx(|cx| scx_boolean::boolean(&body, &drill, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

#[test]
fn a_plate_with_a_hole_through_its_arc_side_shells_open_to_its_closed_form() {
    let b = plate(18.5);
    let open = flat_x(&b, 42.5);
    let out = with_cx(|cx| shell(&b, &[open], mm(-2.0), Join::Extend, cx))
        .unwrap()
        .body;
    let want = 10_400.212_373_846_496;
    let v = vol(&out);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
}

/// The plane face of `b` at `z = at`.
fn flat_z(b: &Brep, at: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            scx_surface::Surface::Plane(s) => {
                s.frame()
                    .z()
                    .as_vec()
                    .cross(Vec3::new(0.0, 0.0, 1.0))
                    .length()
                    < 1e-12
                    && (s.frame().origin().z - at).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

/// A block 40 x 30 x 20 with a hole r 3 through it from top to bottom, its axis at `(5, 15)`,
/// 2 from the side `x = 0`. Shelled 2 open at its bottom (`z = 0`), the hole's wall grown to
/// r 5 runs past the side's offset at `x = 2`; the hole is a feature through two faces, its
/// far rim on the open face. The cavity is the open shell's own: the block's faces but the
/// bottom moved in by 2 (`x` 2..38, `y` 2..28, `z` 0..18, open at `z = 0`), less the hole
/// grown by 2 over its whole height (its foot is on the open face, so the tube around it runs
/// down to `z = 0`, as the wall beside an open face does). Closed form: the body
/// `40 30 20 - pi 3^2 20`, less the cavity `(36 26 - (pi 5^2 - (5^2 acos(3/5) - 3 4))) 18`:
/// 7798.947168368519. A body of planes and one cylinder, it builds by the shell's own route
/// (no change of topology is refused); the plate below takes the same shape through the split.
#[test]
fn a_block_with_a_hole_through_to_its_open_bottom_shells_to_its_closed_form() {
    let b = with_cx(|cx| {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let block = scx_make::block(&frame, [40.0, 30.0, 20.0].map(mm), cx)
            .unwrap()
            .body;
        let at = Frame::new(
            Point3::new(5.0, 15.0, -1.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let drill = scx_make::cylinder(&at, mm(3.0), mm(22.0), cx).unwrap().body;
        scx_boolean::boolean(&block, &drill, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let open = flat_z(&b, 0.0);
    let out = with_cx(|cx| shell(&b, &[open], mm(-2.0), Join::Extend, cx))
        .unwrap()
        .body;
    let want = 7_798.947_168_368_519;
    let v = vol(&out);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
}

/// The plate with the hole drilled through it along x, out of its far end `x = 42.5`, shelled
/// 2 open at that end (row `PF1485`, check (2)): the hole is a feature through two faces, the
/// arc side and the open end, and its grown wall passes the arc side moved in. The cavity is
/// the open shell's own, open at `x = 42.5`: the plate's faces but the end moved in by 2, less
/// the hole grown to r 7 along its whole length to the open end (the tube around it runs out
/// to the end as the walls beside an open face do). Closed form as for the blind hole with the
/// floors at the end: the body `42.5 20 27.5 + pi 10^2 / 2 27.5` less
/// `int 2 sqrt(25 - (y - 12.5)^2) (42.5 + sqrt(100 - (y - 10)^2)) dy`, less the cavity
/// `(42.5 16 + pi 8^2 / 2) 23.5` less
/// `int_{5.5}^{18} 2 sqrt(49 - (y - 12.5)^2) (42.5 + sqrt(64 - (y - 10)^2)) dy`, by tanh-sinh
/// quadrature: 12438.739937682087.
#[test]
fn a_plate_with_a_hole_through_to_its_open_end_shells_to_its_closed_form() {
    let b = plate(60.0);
    let open = flat_x(&b, 42.5);
    let out = with_cx(|cx| shell(&b, &[open], mm(-2.0), Join::Extend, cx))
        .unwrap()
        .body;
    let want = 12_438.739_937_682_087;
    let v = vol(&out);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
}

/// A block 40 x 30 x 20 less a blind hole r 5 down from its top to `z = 10`, its axis at
/// `(x, y)`.
fn holed_block(x: f64, y: f64) -> Brep {
    with_cx(|cx| {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let block = scx_make::block(&frame, [40.0, 30.0, 20.0].map(mm), cx)
            .unwrap()
            .body;
        let at = Frame::new(
            Point3::new(x, y, 10.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let drill = scx_make::cylinder(&at, mm(5.0), mm(11.0), cx).unwrap().body;
        scx_boolean::boolean(&block, &drill, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// The closed shell of `b` by 2 with rounded joins, its volume checked against `want` and
/// the result checked a solid.
fn shells_round_to(b: &Brep, want: f64) {
    let out = with_cx(|cx| shell(b, &[], mm(-2.0), Join::Round, cx))
        .unwrap()
        .body;
    let v = vol(&out);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
}

/// The holed block with the hole at `(6.5, 15)`, 1.5 from the side `x = 0`, shelled closed by
/// 2 with rounded joins (row `PF1524`). The hole grown to r 7 runs 0.5 past that side and
/// through the side's offset at `x = 2`, which cuts the floor circle's tube; the extended join
/// splits the floor circle there, and every piece is rounded (main rounded one piece only and
/// built 9578.602981, half the tube missing). The cavity is the block moved in, less the hole
/// dilated by the ball (r 7 down to its floor, then a quarter torus to the disc at `z = 8`).
/// Closed form: the body `40 30 20 - pi 25 10`, less the cavity `36 26 16` less the dilated
/// hole inside it, whose section at height `z` is the disc of radius `rho(z)` about `x = 6.5`
/// less its segment past `x = 2` (`rho^2 acos(4.5 / rho) - 4.5 sqrt(rho^2 - 4.5^2)`),
/// `rho = 7` over `z` 10..18 and `5 + sqrt(4 - (10 - z)^2)` over 8..10, by tanh-sinh
/// quadrature: 9565.499294768379. The pin's rounded offset of the body by -2 (`offset_solid`)
/// gives the same cavity, 9565.499294768377.
#[test]
fn a_block_with_a_hole_beside_its_side_shells_closed_rounded_to_its_closed_form() {
    shells_round_to(&holed_block(6.5, 15.0), 9_565.499_294_768_379);
}

/// The sibling with the hole at `(6.5, 6.5)`, 1.5 from the sides `x = 0` and `y = 0`: both
/// sides' offsets cut the floor circle's tube. Closed form as above with the section the disc
/// less its two segments past `x = 2` and `y = 2`, plus their overlap past both (in closed
/// form by the antiderivative of `sqrt(rho^2 - u^2)` once `rho > 4.5 sqrt 2`), the torus zone
/// by tanh-sinh quadrature split where the corner `(2, 2)` enters the disc:
/// 9391.829824066466. The same section gives the extended join's 9409.361567747137, which the
/// pin builds to 1e-15; the pin's rounded offset gives 9388.361595217479 (docs/12
/// `round-offset-corner-tube-short`).
#[test]
fn a_block_with_a_hole_in_its_corner_shells_closed_rounded_to_its_closed_form() {
    shells_round_to(&holed_block(6.5, 6.5), 9_391.829_824_066_466);
}

/// A block 60 x 30 x 20 less two blind holes r 5 down from its top to `z = 10`, 12 apart on
/// `y = 15` at `x = 24` and `x = 36`.
fn twin_holed_block() -> Brep {
    with_cx(|cx| {
        let up = |x: f64, y: f64, z: f64| {
            Frame::new(
                Point3::new(x, y, z),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap()
        };
        let mut b = scx_make::block(&up(0.0, 0.0, 0.0), [60.0, 30.0, 20.0].map(mm), cx)
            .unwrap()
            .body;
        for x in [24.0, 36.0] {
            let drill = scx_make::cylinder(&up(x, 15.0, 10.0), mm(5.0), mm(11.0), cx)
                .unwrap()
                .body;
            b = scx_boolean::boolean(&b, &drill, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body;
        }
        b
    })
}

/// The twin-holed block shelled closed by 2 with the extended join (row `PF1508`, the
/// rounded test's companion): the holes grown to r 7 run into each other (12 apart), so the
/// offset refuses the change of topology; the extended shell builds it before the feature
/// split is asked. The cavity is the
/// block moved in, `56 26 16`, less the two grown holes' union, `2 pi 49 - lens(7, 7, 12)`,
/// over `z` 8..18. Closed form: the body `60 30 20 - 2 pi 25 10` less that cavity,
/// 14114.353091340778; the pin's extended offset (`offset_solid`) gives 14114.353091340781.
#[test]
fn a_block_with_two_holes_close_together_shells_closed_to_its_closed_form() {
    let out = with_cx(|cx| shell(&twin_holed_block(), &[], mm(-2.0), Join::Extend, cx))
        .unwrap()
        .body;
    let v = vol(&out);
    let want = 14_114.353_091_340_778;
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
}

/// The same with rounded joins (row `PF1508`): the rounded offset refuses the change of
/// topology, the block is no prism, and the shell is built by the feature split with
/// `Join::Round` (its only test there). The
/// holes' floors (convex rims of the material they take away) grow by the ball: a grown
/// hole's section at height `z` is the disc of radius `rho = 5 + sqrt(4 - (10 - z)^2)` over
/// `z` 8..10, then 7. Closed form: the body less the block moved in less the discs' union
/// (`2 pi rho^2 - lens(rho, rho, 12)` once `rho > 6`), by tanh-sinh quadrature split there:
/// 14052.52081040286. The pin's rounded offset refuses this block (`Unsound`,
/// `NotManifoldSolid`): scx builds past the pin here, held to the closed form.
#[test]
fn a_block_with_two_holes_close_together_shells_closed_rounded_to_its_closed_form() {
    shells_round_to(&twin_holed_block(), 14_052.520_810_402_86);
}

/// The twin-holed block shelled 2 open at its bottom (`z = 0`) with rounded joins (row
/// `PF1508`, open shells under `Join::Round` through the feature split): the grown holes run
/// into each other as in the closed shell, the rounded offset refuses the change of topology,
/// and the split takes the open shell (its holes have no open face). The cavity is the open
/// shell's own, the block's faces but the bottom moved in by 2 (`x` 2..58, `y` 2..28, `z`
/// 0..18, open at `z = 0`), less the same dilated holes over `z` 8..18 (their floors are
/// above the opening, so nothing of them changes). Closed form: the closed shell's
/// 14052.52081040286 less the cavity's added slab `56 26 2` = 2912: 11140.52081040286.
#[test]
fn a_block_with_two_holes_close_together_shells_open_rounded_to_its_closed_form() {
    let b = twin_holed_block();
    let open = flat_z(&b, 0.0);
    let out = with_cx(|cx| shell(&b, &[open], mm(-2.0), Join::Round, cx))
        .unwrap()
        .body;
    let want = 14_052.520_810_402_86 - 56.0 * 26.0 * 2.0;
    let v = vol(&out);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid);
}

/// The plate with the hole drilled through to its open end (row `PF1485`, the hole a feature
/// through two faces) shelled 2 with rounded joins (row `PF1508`, open shells under
/// `Join::Round`). Every edge of the plate and of the hole is convex (the hole has no floor),
/// so the inward offsets meet at every edge and nothing is rounded: the rounded cavity is the
/// set of points at least 2 from every face but the open one, the extended join's cavity, and
/// the closed form is the extended one's, 12438.739937682087. The feature split's grown hole
/// refused `TubeNotCertified` on its spline rim until the tube read a NURBS edge's
/// derivatives from Taylor models (row PF2433).
#[test]
fn a_plate_with_a_hole_through_to_its_open_end_shells_rounded_to_its_closed_form() {
    let b = plate(60.0);
    let open = flat_x(&b, 42.5);
    let out = with_cx(|cx| shell(&b, &[open], mm(-2.0), Join::Round, cx))
        .unwrap()
        .body;
    let want = 12_438.739_937_682_087;
    let v = vol(&out);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid);
}
