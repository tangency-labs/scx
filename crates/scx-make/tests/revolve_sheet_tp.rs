// Written for solidcorex. Apache-2.0.
//! Truth tests for turned profiles (TP-sctests-b, research 81 §48; 83 §5): the pin's
//! `issue_1671_uncapped_revolve_owner`, `issue_1491_revolve_circle_seam_at_profile` and
//! `wr_407_swept_arc_walls_join_without_fold`. Each is judged against a closed form, never a
//! pin number:
//!
//! - the wall of an arc turned half a turn from a pole, and of a slanted line turned a
//!   quarter turn, as a sheet: `theta r^2` (a sphere's lune) and `theta * mean radius *
//!   length` (a cone strip, Pappus), and the sheet is valid;
//! - a whole circle turned a whole turn is the torus of volume `2 pi^2 R r^2`, its only
//!   vertices at the circle's start (the seam lies in the profile's own half-plane), and its
//!   union with a square ring turned the same way has the volume of the swept union of the
//!   two sections, `2 pi R` times (disc + square - overlap), the overlap integrated in
//!   closed form;
//! - two half-turn walls of a rectangle, a quarter turn apart, unite to
//!   `V_A + V_B - V_overlap`;
//! - a cone wall cut through by a square prism whose corner lies on (or a hair either side
//!   of) the wall's lower rim leaves `128 pi - 9` (the pin's #24264
//!   `a_cut_whose_tool_corner_lies_on_a_rim_leaves_a_valid_body`).
//!
//! The pin's owner-identity check (`SmBrep` test #61) and the sweep's B-spline frame fold have
//! no counterpart: a revolve is exact tori, cones and cylinders (81 §48).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI};
use scx_brep::op::PlainCx;

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, ContractError};
use scx_make::{Turn, Wall, revolve, revolve_sheet};
use scx_mass::{RelAccuracy, face_area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::check::{Tolerance, violations};

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(1250.0, -2125.0, 600.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn region(loop_: Vec<Segment>) -> Region {
    Region::new(loop_, vec![], Document::default().resolution()).unwrap()
}

fn polygon(pts: &[[f64; 2]]) -> Region {
    region(
        (0..pts.len())
            .map(|i| {
                Segment::line(
                    p(pts[i][0], pts[i][1]),
                    p(pts[(i + 1) % pts.len()][0], pts[(i + 1) % pts.len()][1]),
                )
            })
            .collect(),
    )
}

fn area_of(b: &Brep, id: scx_brep::FaceId) -> f64 {
    face_area(
        b.face(id).unwrap(),
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn face_of(w: &Wall) -> scx_brep::FaceId {
    match w {
        Wall::Face(f) => *f,
        other => panic!("a whole face expected, not {other:?}"),
    }
}

/// A quarter disc of radius 10 turned half a turn as a sheet: the arc's wall is the quarter
/// sphere `theta r^2 = 100 pi` (a lune from the pole to the equator).
#[test]
fn an_arc_from_the_axis_turned_half_a_turn_is_a_lune() {
    let r = region(vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::arc(p(0.0, 0.0), p(10.0, 0.0), p(0.0, 10.0), Sense::Forward),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ]);
    for frame in [plain(), tilted()] {
        let m = revolve_sheet(
            &r,
            &frame,
            Turn::Partial {
                from: 0.3,
                to: 0.3 + PI,
            },
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap();
        let a = area_of(&m.body, face_of(&m.faces.walls[0][1]));
        assert!((a - 100.0 * PI).abs() <= 1e-9 * 100.0 * PI, "area {a}");
        // the chord along the axis sweeps nothing, the base line a half disc
        assert_eq!(m.faces.walls[0][2], Wall::OnAxis);
        let base = area_of(&m.body, face_of(&m.faces.walls[0][0]));
        assert!((base - 50.0 * PI).abs() <= 1e-9 * 50.0 * PI, "base {base}");
        let bad = violations(&m.body.edit(), Tolerance::default());
        assert!(bad.is_empty(), "{bad:?}");
    }
}

/// A slanted line from radius 20 at height 0 to radius 30 at height 10 turned a quarter turn
/// sweeps a cone strip: `theta * mean radius * length = (pi / 2) 25 sqrt 200`.
#[test]
fn a_slanted_line_turned_a_quarter_is_a_cone_strip() {
    let r = polygon(&[[20.0, 0.0], [30.0, 0.0], [30.0, 10.0]]);
    for frame in [plain(), tilted()] {
        for from in [0.0, 1.0] {
            let m = revolve_sheet(
                &r,
                &frame,
                Turn::Partial {
                    from,
                    to: from + FRAC_PI_2,
                },
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap();
            // the hypotenuse is the third segment as given
            let a = area_of(&m.body, face_of(&m.faces.walls[0][2]));
            let want = FRAC_PI_2 * 25.0 * 200f64.sqrt();
            assert!((a - want).abs() <= 1e-9 * want, "area {a}, truth {want}");
            let bad = violations(&m.body.edit(), Tolerance::default());
            assert!(bad.is_empty(), "{bad:?}");
        }
    }
}

fn circle_region(c: [f64; 2], r: f64, sense: Sense) -> Region {
    region(vec![Segment::circle(p(c[0], c[1]), r, sense)])
}

/// A whole circle of radius 3 about (30, 0) turned a whole turn is a torus of volume
/// `2 pi^2 R r^2`, wound either way and in a tilted frame.
#[test]
fn a_whole_circle_turned_a_whole_turn_is_a_torus_with_its_seam_in_the_profile() {
    let want = 2.0 * PI * PI * 30.0 * 9.0;
    for (name, frame) in [("plain", plain()), ("tilted", tilted())] {
        for sense in [Sense::Forward, Sense::Reversed] {
            let r = circle_region([30.0, 0.0], 3.0, sense);
            let m = revolve(
                &r,
                &frame,
                Turn::Full,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap();
            assert_eq!(m.body.faces().len(), 1, "{name} {sense:?}");
            let v = vol(&m.body);
            assert!(
                (v - want).abs() <= 1e-9 * want,
                "{name} {sense:?}: {v}, truth {want}"
            );
            // every vertex lies in the profile's own half-plane: local z = 0 and local x > 0
            for vx in m.body.vertices() {
                let d = vx.point() - frame.origin();
                let (lx, lz) = (d.dot(*frame.x()), d.dot(*frame.z()));
                assert!(lz.abs() <= 1e-9 && lx > 0.0, "{name}: vertex ({lx}, {lz})");
            }
            let bad = violations(&m.body.edit(), Tolerance::default());
            assert!(bad.is_empty(), "{bad:?}");
        }
    }
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap().body
}

fn proved(body: &Brep, what: &str) {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match scx_check::contract(body, &mut cx, Contacts::Radial) {
        Ok(_) | Err(ContractError::Mass(_)) => {}
        Err(e) => panic!("{what}: {e:?}"),
    }
}

/// The area of the disc of radius `r` and the square of half side `h` about one centre, the
/// overlap in closed form: columns `|x| < c` (c = sqrt(r^2 - h^2)) hold the square's full
/// height, the rest the disc's chord.
fn disc_square_overlap(r: f64, h: f64) -> f64 {
    let c = (r * r - h * h).sqrt();
    let antiderivative = |x: f64| 0.5 * (x * (r * r - x * x).sqrt() + r * r * (x / r).asin());
    2.0 * c * 2.0 * h + 2.0 * 2.0 * (antiderivative(h) - antiderivative(c))
}

/// The round bar and a square ring of side 5 turned about the same axis: the union is the
/// sweep of the two sections' union, Pappus: `2 pi R` times `25 + 9 pi - overlap`.
#[test]
fn a_round_bar_united_with_a_square_ring_has_the_swept_union_volume() {
    let round = revolve(
        &circle_region([30.0, 0.0], 3.0, Sense::Forward),
        &plain(),
        Turn::Full,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let ring = revolve(
        &polygon(&[[27.5, -2.5], [32.5, -2.5], [32.5, 2.5], [27.5, 2.5]]),
        &plain(),
        Turn::Full,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let joined = run(&round, &ring, BooleanOp::Union);
    proved(&joined, "bar and ring");
    let want = 2.0 * PI * 30.0 * (25.0 + 9.0 * PI - disc_square_overlap(3.0, 2.5));
    let v = vol(&joined);
    assert!((v - want).abs() <= 1e-8 * want, "{v}, truth {want}");
}

/// Two walls 12 thick and 60 tall, half-turn arcs a quarter turn apart (radii 44 to 56 over
/// 0 to 180 degrees, 52 to 64 over 90 to 270), share the planes at heights 0 and 60 and
/// overlap over a quarter turn: their union is `V_A + V_B - V_overlap`.
#[test]
fn two_overlapping_walls_with_coplanar_ends_unite_to_the_closed_form() {
    let wall = |r0: f64, r1: f64, from: f64, to: f64| {
        revolve(
            &polygon(&[[r0, 0.0], [r1, 0.0], [r1, 60.0], [r0, 60.0]]),
            &plain(),
            Turn::Partial { from, to },
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body
    };
    let ring = |r0: f64, r1: f64| r1 * r1 - r0 * r0;
    let a = wall(44.0, 56.0, 0.0, PI);
    let b = wall(52.0, 64.0, FRAC_PI_2, 3.0 * FRAC_PI_2);
    let want = 60.0 * (PI / 2.0) * ring(44.0, 56.0) + 60.0 * (PI / 2.0) * ring(52.0, 64.0)
        - 60.0 * (PI / 4.0) * ring(52.0, 56.0);
    for (x, y) in [(&a, &b), (&b, &a)] {
        let joined = run(x, y, BooleanOp::Union);
        proved(&joined, "walls");
        let v = vol(&joined);
        assert!((v - want).abs() <= 1e-8 * want, "{v}, truth {want}");
    }
}

/// A torus (major 6, minor 2) off the origin, scaled by 2 and by 0.5 about the origin, loses a
/// ball of 1.5 times the scale lying inside its tube: the body keeps its volume's closed form
/// `s^3 (2 pi^2 R r^2 - 4/3 pi 1.5^3)` (the pin's `wr508_transform_matrix_sizes_a_lone_torus`
/// without its kernel-context size state, which scx does not have).
#[test]
fn a_scaled_torus_less_a_ball_in_its_tube_has_the_closed_form_volume() {
    use scx_num::math::Affine;
    use scx_num::units::Length;
    use scx_testkit::bodies::made::sphere;
    let frame = Frame::new(
        Point3::new(10.0, 5.0, 3.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    for s in [2.0, 0.5] {
        let torus = revolve(
            &circle_region([6.0, 0.0], 2.0, Sense::Forward),
            &frame,
            Turn::Full,
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let mut d = torus.edit();
        d.transform(
            &Affine::uniform_scaling(Point3::ORIGIN, s).unwrap(),
            &Document::default(),
        )
        .unwrap();
        let torus = d.finish(&Document::default()).unwrap().0;
        // the tube's centre circle meets the frame's x axis at (16, 5, 3) before the scale
        let ball_frame = Frame::new(
            Point3::new(16.0 * s, 5.0 * s, 3.0 * s),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let ball = sphere(&ball_frame, Length::from_mm(1.5 * s), &Document::default())
            .unwrap()
            .body;
        let cut = run(&torus, &ball, BooleanOp::Subtract);
        proved(&cut, "torus less ball");
        let want = s * s * s * (2.0 * PI * PI * 6.0 * 4.0 - 4.0 / 3.0 * PI * 1.5 * 1.5 * 1.5);
        let v = vol(&cut);
        assert!(
            (v - want).abs() <= 1e-8 * want,
            "scale {s}: {v}, truth {want}"
        );
    }
}

/// The profile `(r, z)` (closed, counter-clockwise) turned a whole turn about z.
fn turned_about_z(profile: &[[f64; 2]]) -> Brep {
    // The region in the frame's x, y plane is turned about its y axis: x the radius, y the
    // height along world z.
    let about_z = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    revolve(
        &polygon(profile),
        &about_z,
        Turn::Full,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// A through cut of `body` by a 3 square prism standing on z from `z[0]` to `z[1]`, one corner
/// at `corner`, one side along `ray` (a unit direction) and the other square to it,
/// counter-clockwise: the side across the ray is the plane tangent there to the circle about
/// z through the corner. `Ok(Ok(v))` is a valid body of volume `v`, `Ok(Err(e))` a stated
/// refusal or unsupported case, and `Err` an invalid body or a defect.
fn cut_at_a_rim(
    body: &Brep,
    corner: [f64; 2],
    ray: [f64; 2],
    z: [f64; 2],
) -> Result<Result<f64, BooleanError>, String> {
    let doc = Document::default();
    let tool = scx_testkit::bodies::made::block(
        &Frame::new(
            Point3::new(corner[0], corner[1], z[0]),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(ray[0], ray[1], 0.0),
        )
        .unwrap(),
        [3.0, 3.0, z[1] - z[0]].map(scx_num::units::Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match boolean(body, &tool, BooleanOp::Subtract, &mut cx) {
        Ok(cut) => {
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            match scx_check::contract(&cut.body, &mut cx, Contacts::Radial) {
                Ok(_) | Err(ContractError::Mass(_)) => Ok(Ok(vol(&cut.body))),
                Err(e) => Err(format!("{e:?}")),
            }
        }
        Err(e @ (BooleanError::Refused(_) | BooleanError::Unsupported(_))) => Ok(Err(e)),
        Err(e) => Err(format!("{e:?}")),
    }
}

/// Whether `e` is the refusal of a wall thinner than the resolution (`PF506`).
fn thinner(e: &BooleanError) -> bool {
    matches!(
        e,
        BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { .. })
    )
}

/// The corner radii read round a rim of radius `rim` (the pin's `radii_round_a_rim`, its
/// contact tolerance read as the resolution's zone): a hair inside it, from a third of the
/// zone down to a hundred-thousandth of it, on it, and a ten-thousandth of the zone outside it.
fn radii_round_a_rim(rim: f64) -> Vec<f64> {
    let zone = Document::default().resolution().zone().mm();
    let mut radii: Vec<f64> = [0.3, 0.1, 0.03, 0.01, 3e-3, 1e-3, 3e-4, 1e-4, 1e-5]
        .iter()
        .map(|f| rim - f * zone)
        .collect();
    radii.extend([rim, rim + 1e-4 * zone]);
    radii
}

/// The 45 degree ray, from `FRAC_1_SQRT_2` and from the cosine and sine of 45 degrees, whose
/// last bits differ.
fn rays_at_45() -> [[f64; 2]; 2] {
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let a = 45.0_f64.to_radians();
    [[s, s], [scx_num::fmath::cos(a), scx_num::fmath::sin(a)]]
}

/// #24264 (PF71): a through cut whose tool has a corner on a body's rim. The body is a thin
/// cone wall, the profile (4, 0) (12, 8) (12, 9) (4, 1) turned a whole turn about z (volume
/// 128 pi by Pappus: area 8, centroid radius 8); its lower rim is the circle r = 4 at z = 0.
/// The tool is a 3 square prism turned 45 degrees with a corner at radius `corner_r` on the 45
/// degree ray, one side along the ray and the other square to it, tangent to the circle of
/// that radius, so it lies outside r = 4 but for a lens at most 1e-5 deep. Where the wall is
/// r in [4, 12] its height is 1, so the cut removes the square's 9 and leaves 128 pi - 9 (the
/// lens's area is under 1e-7). A `corner_r` of 0 is the reported script, its square written
/// to six digits (its corner 3e-7 inside the circle). Every radius at, inside, or past the
/// resolution outside the rim is one valid body. A corner 1e-12 to 1e-6 outside the rim
/// leaves, along the tool's side, a wall that thin between the tool and the wall's inside
/// (the cylinder r = 4): a wall between two voids thinner than the resolution along a
/// tangent line, refused `ThinnerThanResolution` by scx's ruling (`PF506`), where the pin's
/// contact tolerance closes it into an edge of four fins
/// (`bug:sub-resolution-wall-pinched-to-four-fins`). At 1e-12 the wall was read as an exact
/// touch while the guard took `EPS_REL` of the faces' size (2e-11 here) as its feet's
/// rounding; the feet are closed forms, exact to about 5e-14 (PF2924), so it is the same
/// wall as at 1e-10. The pin builds it (volume 128 pi - 9, valid).
#[test]
fn a_cut_whose_tool_corner_lies_on_a_cone_walls_rim_leaves_its_volume() {
    let wall = turned_about_z(&[[4.0, 0.0], [12.0, 8.0], [12.0, 9.0], [4.0, 1.0]]);
    let want = 128.0 * PI - 9.0;
    assert!((vol(&wall) - 128.0 * PI).abs() <= 1e-9 * 128.0 * PI);
    let mut failed = Vec::new();
    for corner_r in [
        0.0,
        4.0 - 3e-7,
        4.0 + 3e-7,
        4.0 - 1e-7,
        4.0 - 1e-6,
        4.0 + 1e-6,
        4.0 + 1e-7,
        4.0,
        4.0 - 1e-5,
        4.0 - 3e-5,
        4.0 + 1e-9,
        4.0 + 1e-3,
        4.0 - 1e-9,
        4.0 - 3e-10,
        4.0 - 1e-10,
        4.0 - 3e-9,
        4.0 - 1e-11,
        4.0 - 1e-12,
        4.0 + 1e-12,
        4.0 + 1e-10,
    ] {
        let s = core::f64::consts::FRAC_1_SQRT_2;
        // The corner, and the side along the 45 degree ray.
        let (corner, along) = if corner_r == 0.0 {
            (
                [2.828427, 2.828427],
                [4.949747 - 2.828427, 4.949747 - 2.828427],
            )
        } else {
            ([corner_r * s, corner_r * s], [s, s])
        };
        let sliver = [
            4.0 + 1e-12,
            4.0 + 1e-10,
            4.0 + 1e-9,
            4.0 + 1e-7,
            4.0 + 3e-7,
            4.0 + 1e-6,
        ]
        .contains(&corner_r);
        match cut_at_a_rim(&wall, corner, along, [-5.0, 15.0]) {
            Ok(Err(e)) if sliver && thinner(&e) => {}
            Ok(Ok(v)) if !sliver && (v - want).abs() <= 1e-6 => {}
            got => failed.push(format!("corner at r = {corner_r}: {got:?} against {want}")),
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The pin's sweep of the same wall at other slopes `s = dr/dz` (1, a slender 0.01, steep 10
/// and 100, flat 1000), the profile (4, 0) (12, 8/s) (12, 8/s + 1) (4, 1): each is 1 high
/// over r in [4, 12], so its volume is 128 pi and the square cut through it leaves
/// 128 pi - 9. Each radius round the rim, each way of writing the ray, leaves that body; the
/// one a ten-thousandth of the zone outside the rim may instead be refused
/// `ThinnerThanResolution` (`PF506`), as above. The slender wall (slope 0.01, 4.6e-3 thick
/// at the rim) with the corner 0.3 to 0.03 of the zone inside its rim, an edge dipping less
/// than the coincidence across a face beside its tangent point, builds too: the dip is
/// proved a touch and the tangent point records the spread (boolean slice 12; it was
/// `TouchSpread`).
#[test]
fn a_cut_at_the_rim_of_a_cone_wall_at_any_slope_leaves_its_volume() {
    let want = 128.0 * PI - 9.0;
    let mut failed = Vec::new();
    for s in [1.0, 0.01, 10.0, 100.0, 1000.0] {
        let hz = 8.0 / s;
        let wall = turned_about_z(&[[4.0, 0.0], [12.0, hz], [12.0, hz + 1.0], [4.0, 1.0]]);
        for ray in rays_at_45() {
            for r in radii_round_a_rim(4.0) {
                match cut_at_a_rim(&wall, [r * ray[0], r * ray[1]], ray, [-1.0, hz + 2.0]) {
                    Ok(Err(e)) if r > 4.0 && thinner(&e) => {}
                    Ok(Ok(v)) if (v - want).abs() <= 1e-6 => {}
                    got => {
                        failed.push(format!("s = {s}, r = {r}, {ray:?}: {got:?} against {want}"))
                    }
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The pin's walls and cones the sweep above does not make, each cut round its rim, never an
/// invalid body (a stated refusal is allowed): a wall of slope 1e-3, the profile (4, 0)
/// (4.008, 8) (5.008, 8) (5, 0), whose section through its rim is a hyperbola of vertex
/// radius 0.004 rising 8 over 0.25; a solid frustum narrowing up z (radii 12 and 4) cut at
/// its top rim; and a solid cone whose apex the tool's side plane passes through, or within
/// 1e-9 of.
#[test]
fn a_cut_at_the_rim_of_a_steep_wall_or_a_solid_cone_is_never_an_invalid_body() {
    let doc = Document::default();
    let mm = scx_num::units::Length::from_mm;
    let up = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let steep = turned_about_z(&[[4.0, 0.0], [5.0, 0.0], [5.008, 8.0], [4.008, 8.0]]);
    let frustum = scx_testkit::bodies::made::cone(&up, [mm(12.0), mm(4.0)], mm(8.0), &doc)
        .unwrap()
        .body;
    let solid = scx_testkit::bodies::made::cone(&up, [mm(4.0), mm(0.0)], mm(8.0), &doc)
        .unwrap()
        .body;
    let a = 200.0_f64.to_radians();
    let rays = [
        rays_at_45()[0],
        [scx_num::fmath::cos(a), scx_num::fmath::sin(a)],
    ];
    let mut failed = Vec::new();
    for ray in rays {
        for r in radii_round_a_rim(4.0) {
            for (what, body) in [("steep wall", &steep), ("frustum", &frustum)] {
                if let Err(e) = cut_at_a_rim(body, [r * ray[0], r * ray[1]], ray, [-1.0, 10.0]) {
                    failed.push(format!("{what}, r = {r}, {ray:?}: {e}"));
                }
            }
        }
        for r in [0.0, 1e-9, -1e-9] {
            if let Err(e) = cut_at_a_rim(&solid, [r * ray[0], r * ray[1]], ray, [-1.0, 10.0]) {
                failed.push(format!("apex, r = {r}, {ray:?}: {e}"));
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The body of #25328 turned about z: a bore of radius 5 from z 0 to -4, a cone out to radius
/// 6.5 at z = -20, and the outside radius 9; its profile in the half plane x = 0, y > 0 (the
/// frame's x along y, its y along z). Its cone face is reversed: its `v` runs down z.
fn bored_and_coned() -> Brep {
    let body_frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    revolve(
        &polygon(&[
            [9.0, 0.0],
            [5.0, 0.0],
            [5.0, -4.0],
            [6.5, -20.0],
            [9.0, -20.0],
        ]),
        &body_frame,
        Turn::Full,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// #25328 (PF112): a bored and coned body turned about z (bore r 5 from z 0 to -4, a cone out
/// to r 6.5 at z = -20, outer r 9), cut by a ball-ended hole of radius 4 turned about the line
/// (x, y) = (0, -2.5): a cylinder from below the body up to its ball's centre at
/// z = -(4 + sqrt 9.75) + d, and the half ball above it. At d = 0 the ball touches the circle
/// where the bore turns into the cone, at (0, -5, -4): the centre is 2.5 from that point in y
/// and sqrt 9.75 in z, and 2.5^2 + 9.75 = 4^2. The ball's seam (the profile's half plane)
/// passes through that point, and a ball lifted by d > 0 cuts across the circle a cap of
/// height about d over a width of about 5e-5 at d = 2e-10. `Ok(Ok(v))` is one valid solid of
/// volume `v`, `Ok(Err(e))` a stated refusal or unsupported case, `Err` anything else.
fn ball_hole_cut(d: f64) -> Result<Result<f64, BooleanError>, String> {
    let doc = Document::default();
    let mut cx = PlainCx::new();
    // The body's profile in the half plane x = 0, y > 0 (the frame's x along y, its y along z).
    let body_frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let body = revolve(
        &polygon(&[
            [9.0, 0.0],
            [5.0, 0.0],
            [5.0, -4.0],
            [6.5, -20.0],
            [9.0, -20.0],
        ]),
        &body_frame,
        Turn::Full,
        &mut cx.cx(&doc),
    )
    .map_err(|e| format!("body: {e:?}"))?
    .body;
    // The hole's profile in the half plane x = 0, y < -2.5 (the frame's x along -y).
    let zc = -(4.0 + 9.75_f64.sqrt()) + d;
    let hole_frame = Frame::new(
        Point3::new(0.0, -2.5, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
    )
    .unwrap();
    let hole_profile = region(vec![
        Segment::line(p(0.0, zc + 4.0), p(0.0, -20.0)),
        Segment::line(p(0.0, -20.0), p(4.0, -20.0)),
        Segment::line(p(4.0, -20.0), p(4.0, zc)),
        Segment::arc(p(0.0, zc), p(4.0, zc), p(0.0, zc + 4.0), Sense::Forward),
    ]);
    let hole = revolve(&hole_profile, &hole_frame, Turn::Full, &mut cx.cx(&doc))
        .map_err(|e| format!("hole: {e:?}"))?
        .body;
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut bcx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match boolean(&body, &hole, BooleanOp::Subtract, &mut bcx) {
        Ok(cut) => {
            let mut ccx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            match scx_check::contract(&cut.body, &mut ccx, Contacts::Radial) {
                Ok(_) | Err(ContractError::Mass(_)) => {}
                Err(e) => return Err(format!("{e:?}")),
            }
            let solids = cut.body.lumps().count();
            if solids != 1 {
                return Err(format!("{solids} solids"));
            }
            Ok(Ok(vol(&cut.body)))
        }
        Err(e @ (BooleanError::Refused(_) | BooleanError::Unsupported(_))) => Ok(Err(e)),
        Err(e) => Err(format!("{e:?}")),
    }
}

/// A ball-ended hole whose ball touches a circular edge of the body, or cuts across it by a
/// hair (1e-10 or 2e-10, where the crossing near the ball's seam is known only to far more
/// than its width), builds one valid solid at every lift d, with the volume the touch bounds
/// (the pin's `a_ball_ended_hole_cutting_a_hair_across_a_circular_edge_cuts_like_the_touch`).
/// Lifting the hole by d adds to the tool exactly a slab of its cylinder, radius 4 and height
/// d, so the cut's volume differs from the touch's by at most 16 pi |d|, and falls as d grows;
/// 1e-9 of the volume covers the volume integration's accuracy. A ball lifted past the touch
/// (d > 0), an edge dipping less than the coincidence across a face beside its tangent
/// point, builds too: the dip is proved a touch and the tangent point records the spread
/// (boolean slice 12; it was `TouchSpread`, where the pin gives the merged point a definition
/// on the ball's seam, `topology_intersector::seam_straddle`).
#[test]
fn a_ball_ended_hole_cutting_a_hair_across_a_circular_edge_cuts_like_the_touch() {
    let mut failed = Vec::new();
    let mut volumes = Vec::new();
    for d in [-1e-9, 0.0, 1e-10, 2e-10, 1e-9] {
        match ball_hole_cut(d) {
            Ok(Ok(v)) => volumes.push((d, v)),
            got => failed.push(format!("d {d}: {got:?}")),
        }
    }
    if let Some(&(_, touch)) = volumes.iter().find(|(d, _)| *d == 0.0) {
        let rounding = 1e-9 * touch;
        for &(d, v) in &volumes {
            if (v - touch).abs() > 16.0 * PI * d.abs() + rounding {
                failed.push(format!("d {d}: volume {v} against the touch's {touch}"));
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A ball of radius 4 about (0, -2, -9) pokes through the reversed cone face of the bored and
/// coned body (its inside cone, radius 5.47 at the ball's centre height, where the ball
/// reaches 6 from the axis) in one closed loop inside that face. The wall it takes in is
/// 6.0504007412 (the integral over z of the ball's disc outside the cone's circle, by the
/// midpoint rule to 1e-11). The face-pair prune read a reversed cone as its mirror about its
/// frame's xy plane, proved the pair apart, and the cut, union and intersection came back as
/// if the ball missed the body.
#[test]
fn a_ball_through_a_reversed_cone_face_cuts_its_wall() {
    let doc = Document::default();
    let mm = scx_num::units::Length::from_mm;
    let body = bored_and_coned();
    let ball = scx_testkit::bodies::made::sphere(
        &Frame::new(
            Point3::new(0.0, -2.0, -9.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        mm(4.0),
        &doc,
    )
    .unwrap()
    .body;
    let (wall, tube, sphere) = (6.050_400_741_2, vol(&body), 256.0 * PI / 3.0);
    for (op, want) in [
        (BooleanOp::Subtract, tube - wall),
        (BooleanOp::Union, tube + sphere - wall),
        (BooleanOp::Intersect, wall),
    ] {
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let got = vol(&boolean(&body, &ball, op, &mut cx).unwrap().body);
        assert!(
            (got - want).abs() <= 1e-8 * tube,
            "{op:?}: {got} against {want}"
        );
    }
}
