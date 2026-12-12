// Written for solidcorex. Apache-2.0.
//! The pin's kernel `coplanar` and `pinch` cases (TP-kernel-c, 81 §46): Booleans of bodies
//! with faces in one plane, and of outlines that touch (a circle tangent to a side, a corner
//! on an edge, holes touching each other). Every volume is the closed form the two bodies
//! define; no number comes from the pin.
//!
//! - a channel cut up to the face a rib stands on removes the channel and leaves the rib;
//! - a pocket or a pad on a face lying in the tool's plane;
//! - a disc joined into a hole it fills, at three heights;
//! - a block flush with a hemisphere's flat face; a cylinder and a sphere sharing a great
//!   circle, on four axes;
//! - a hole tangent to the block's side from inside, a small disc tangent inside a larger
//!   one, a hole tangent to a flat side of a stepped block, a row of touching holes, a
//!   stepped block cut by a disc tangent to its back side;
//! - a split line that ends past the last chord of a disc's rim still splits the disc's cap.
#![allow(
    clippy::disallowed_methods, // test fixtures' closed forms; the tested paths use fmath
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId, RegionId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{Region, Segment, Span, block, cylinder, extrude, sphere};

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let zv = Vec3::new(z[0], z[1], z[2]);
    let x = if z[2].abs() > 0.5 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let x = x - zv * (x.dot(zv) / zv.dot(zv));
    Frame::new(Point3::new(o[0], o[1], o[2]), zv, x).unwrap()
}

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    block(&frame(lo, [0.0, 0.0, 1.0]), size, &Document::default())
        .unwrap()
        .body
}

fn rod(o: [f64; 3], axis: [f64; 3], r: f64, h: f64) -> Brep {
    cylinder(
        &frame(o, axis),
        Length::from_mm(r),
        Length::from_mm(h),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn ball(c: [f64; 3], r: f64) -> Brep {
    sphere(
        &frame(c, [0.0, 0.0, 1.0]),
        Length::from_mm(r),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn p2(p: [f64; 2]) -> Point2 {
    Point2::new(p[0], p[1])
}

/// The prism of a polygon, anticlockwise or not, between `z0` and `z1`.
fn prism_of(segs: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    extrude(
        &region,
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        Span::new(Length::from_mm(z0), Length::from_mm(z1)),
        &doc,
    )
    .unwrap()
    .body
}

fn poly(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| Segment::line(p2(pts[i]), p2(pts[(i + 1) % pts.len()])))
        .collect()
}

fn rect_prism(x0: f64, y0: f64, x1: f64, y1: f64, z0: f64, z1: f64) -> Brep {
    prism_of(poly(&[[x0, y0], [x1, y0], [x1, y1], [x0, y1]]), z0, z1)
}

fn disc_prism(cx: f64, cy: f64, r: f64, z0: f64, z1: f64) -> Brep {
    prism_of(
        vec![Segment::circle(p2([cx, cy]), r, Sense::Forward)],
        z0,
        z1,
    )
}

fn try_op(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, BooleanError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).map(|d| d.body)
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    try_op(a, b, o).unwrap_or_else(|e| panic!("{o:?}: {e:?}"))
}

fn solid_regions(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

fn region_volume(b: &Brep, r: RegionId) -> f64 {
    b.region(r)
        .unwrap()
        .shells()
        .map(|s| {
            let e =
                scx_mass::enclose_shell(b, s.id(), 1e-4, &mut Budget::unlimited(), &Stop::new())
                    .unwrap();
            0.5 * (e.lo + e.hi)
        })
        .sum()
}

/// The body's volume as the solid regions' shells sum (to `1e-4` each).
fn volume(b: &Brep) -> f64 {
    b.regions()
        .filter(|r| r.is_solid())
        .map(|r| region_volume(b, r.id()))
        .sum()
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: got {got}, want {want}"
    );
}

/// A 200 x 100 x 20 block with a rib across it, 20 wide, from the top face up to z = 30.
fn ribbed() -> Brep {
    let rib = cuboid([90.0, 0.0, 20.0], [110.0, 100.0, 30.0]);
    op(
        &cuboid([0.0; 3], [200.0, 100.0, 20.0]),
        &rib,
        BooleanOp::Union,
    )
}

#[test]
fn a_cut_up_to_a_face_leaves_what_stands_on_the_face() {
    // A channel y 30..70, z 10..20, longer than the block: its top lies in the plane of the
    // face the rib stands on. It takes 200 x 40 x 10 and nothing of the rib.
    let body = ribbed();
    let channel = cuboid([-20.0, 30.0, 10.0], [220.0, 70.0, 20.0]);
    let cut = op(&body, &channel, BooleanOp::Subtract);
    assert_eq!(solid_regions(&cut), 1);
    near(volume(&cut), volume(&body) - 80_000.0, 1e-9, "cut");
    near(
        volume(&body),
        400_000.0 + 20.0 * 100.0 * 10.0,
        1e-9,
        "ribbed",
    );
}

#[test]
fn a_pocket_and_a_pad_on_a_face_in_the_tools_plane() {
    let block = cuboid([0.0; 3], [200.0, 100.0, 20.0]);
    // A pocket 50 x 60 x 5 from the top face: 15 000 less.
    let pocket = cuboid([75.0, 20.0, 15.0], [125.0, 80.0, 20.0]);
    near(
        volume(&op(&block, &pocket, BooleanOp::Subtract)),
        400_000.0 - 15_000.0,
        1e-9,
        "pocket",
    );
    // A pad 50 x 60 x 10 on the top face: 30 000 more, still one piece.
    let pad = cuboid([75.0, 20.0, 20.0], [125.0, 80.0, 30.0]);
    let joined = op(&block, &pad, BooleanOp::Union);
    assert_eq!(solid_regions(&joined), 1);
    near(volume(&joined), 400_000.0 + 30_000.0, 1e-9, "pad");
}

#[test]
fn a_disc_joined_into_the_hole_it_fills_adds_its_own_volume() {
    // A block with a through hole of 20 at (150, 50); a disc fills the hole over 0..1, 5..8
    // or 19..20 (its wall on the hole's wall, its faces flush with the block's at the ends).
    let block = cuboid([0.0; 3], [200.0, 100.0, 20.0]);
    let hole = rod([150.0, 50.0, -1.0], [0.0, 0.0, 1.0], 20.0, 22.0);
    let drilled = op(&block, &hole, BooleanOp::Subtract);
    near(
        volume(&drilled),
        400_000.0 - PI * 400.0 * 20.0,
        1e-6,
        "drilled",
    );
    for (z0, z1) in [(0.0, 1.0), (5.0, 8.0), (19.0, 20.0)] {
        let disc = rod([150.0, 50.0, z0], [0.0, 0.0, 1.0], 20.0, z1 - z0);
        let r = op(&drilled, &disc, BooleanOp::Union);
        assert_eq!(solid_regions(&r), 1, "{z0}..{z1}");
        near(
            volume(&r) - volume(&drilled),
            PI * 400.0 * (z1 - z0),
            1e-6,
            &format!("{z0}..{z1}"),
        );
    }
}

#[test]
fn a_block_flush_with_the_flat_face_of_a_hemisphere_joins_exactly() {
    // A hemisphere (r 20) and a block x 5..35, y -30..30, z 0..25 both stand on z = 0. The
    // block takes the part of the dome beyond x = 5, half a cap of height 15: the union is
    // the dome and the block less that.
    let (r, x0) = (20.0, 5.0);
    let below = cuboid([-40.0; 3], [40.0, 40.0, 0.0]);
    let dome = op(&ball([0.0; 3], r), &below, BooleanOp::Subtract);
    let block = cuboid([x0, -30.0, 0.0], [35.0, 30.0, 25.0]);
    let h = r - x0;
    let want = 2.0 / 3.0 * PI * r.powi(3) - PI * h * h * (3.0 * r - h) / 6.0 + 30.0 * 60.0 * 25.0;
    for (a, b) in [(&dome, &block), (&block, &dome)] {
        let joined = op(a, b, BooleanOp::Union);
        assert_eq!(solid_regions(&joined), 1);
        near(volume(&joined), want, 1e-6, "dome and block");
    }
}

#[test]
fn a_cylinder_and_a_sphere_sharing_a_great_circle_join_on_any_axis() {
    // A cylinder of radius 2 and height 16 with a sphere of radius 2 centred on its base: the
    // cylinder with a hemispherical end, pi 4 16 + 2/3 pi 8. The cap's rim is a great circle
    // through the sphere's poles.
    let want = PI * 4.0 * 16.0 + 2.0 / 3.0 * PI * 8.0;
    for axis in [
        [0.0, -1.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 0.0, -1.0],
    ] {
        let c = rod([0.0; 3], axis, 2.0, 16.0);
        let s = ball([0.0; 3], 2.0);
        let joined = op(&c, &s, BooleanOp::Union);
        assert_eq!(solid_regions(&joined), 1, "{axis:?}");
        near(volume(&joined), want, 1e-6, &format!("{axis:?}"));
    }
}

#[test]
fn a_hole_tangent_to_a_side_from_inside_leaves_one_piece() {
    let block = rect_prism(0.0, 0.0, 31.0, 29.0, 0.0, 10.0);
    let hole = disc_prism(5.0, 14.5, 5.0, -1.0, 11.0);
    let res = op(&block, &hole, BooleanOp::Subtract);
    assert_eq!(solid_regions(&res), 1);
    near(volume(&res), (899.0 - PI * 25.0) * 10.0, 1e-6, "hole");
}

/// The two rims leave their common point along one tangent with the same sweep, so the trace
/// orders them by curvature (81 §34c); the answer is the same bytes run again.
#[test]
fn a_disc_standing_on_a_larger_one_tangent_inside_joins() {
    let small = disc_prism(-2.0, 0.0, 10.0, 0.0, 10.0);
    let big = disc_prism(0.0, 0.0, 12.0, 10.0, 20.0);
    let res = op(&small, &big, BooleanOp::Union);
    let again = op(&small, &big, BooleanOp::Union);
    assert_eq!(format!("{res:?}"), format!("{again:?}"));
    assert_eq!(solid_regions(&res), 1);
    near(volume(&res), PI * (100.0 + 144.0) * 10.0, 1e-6, "discs");
}

#[test]
fn a_hole_tangent_to_a_flat_side_of_a_stepped_block_cuts_exactly() {
    let block = rect_prism(0.0, 0.0, 40.0, 40.0, 0.0, 5.0);
    let boss = rect_prism(10.0, 10.0, 40.0, 30.0, 5.0, 15.0);
    let stepped = op(&block, &boss, BooleanOp::Union);
    let hole = disc_prism(35.0, 20.0, 5.0, -1.0, 20.0);
    let res = op(&stepped, &hole, BooleanOp::Subtract);
    assert_eq!(solid_regions(&res), 1);
    near(
        volume(&res),
        8000.0 + 6000.0 - PI * 25.0 * 15.0,
        1e-6,
        "hole",
    );
}

#[test]
fn a_row_of_touching_holes_through_a_stepped_plate_cuts_exactly() {
    // Holes of 5 on a 5 mm pitch: the walls between them have no thickness.
    let plate = rect_prism(0.0, 0.0, 30.0, 35.0, 0.0, 7.5);
    let notch = rect_prism(0.0, 30.0, 22.5, 50.0, 2.5, 25.0);
    let mut body = op(&plate, &notch, BooleanOp::Subtract);
    for x in [15.45, 20.45, 25.45] {
        body = op(
            &body,
            &disc_prism(x, 15.7, 2.5, -5.0, 7.5),
            BooleanOp::Subtract,
        );
    }
    assert_eq!(solid_regions(&body), 1);
    near(
        volume(&body),
        7312.5 - 3.0 * PI * 6.25 * 7.5,
        1e-6,
        "touching holes",
    );
}

#[test]
fn a_disc_cut_tangent_to_the_back_of_a_stepped_block_leaves_two_posts_at_an_edge_of_four_fins() {
    // A block 31 x 29 x 10 with a step 25 x 9 on its back raised to 20; a disc of 25 at
    // (18.5, 4) tangent to the back side y = 29 from inside is cut through: two posts meeting
    // only along the tangent line, the pin's edge of four fins (`PF3057`, ruling B of 12-12).
    // Changed on purpose: PF2887 refused it `ThinnerThanResolution` as a split (opening the
    // back face along the line left two posts sharing nothing), and scx before PF2887 built
    // the posts apart. Each column at x keeps 25 - sqrt(625 - (x - 18.5)^2) of depth, 20 high
    // for x < 25 and 10 beyond.
    let block = rect_prism(0.0, 0.0, 31.0, 29.0, 0.0, 10.0);
    let back = rect_prism(0.0, 20.0, 25.0, 29.0, 10.0, 20.0);
    let stepped = op(&block, &back, BooleanOp::Union);
    let tool = disc_prism(18.5, 4.0, 25.0, -1.0, 21.0);
    let res = op(&stepped, &tool, BooleanOp::Subtract);
    assert_eq!(solid_regions(&res), 2);
    assert_eq!(res.edges().filter(|e| e.fins().len() == 4).count(), 1);
    assert!(res.removed().is_empty());
    let f = |u: f64| u / 2.0 * (625.0 - u * u).sqrt() + 312.5 * (u / 25.0).asin();
    let kept = |a: f64, b: f64| 25.0 * (b - a) - (f(b - 18.5) - f(a - 18.5));
    near(
        volume(&res),
        20.0 * kept(0.0, 25.0) + 10.0 * kept(25.0, 31.0),
        1e-6,
        "posts",
    );
}

#[test]
fn a_diamond_cut_through_a_square_leaves_four_corner_posts() {
    // The diamond's corners are on the square's edge midpoints: four posts of 5 x 5 / 2 x 10
    // each... the square is 400, the diamond 200, so 200 x 10 = 2000 stays in four pieces.
    let square = rect_prism(0.0, 0.0, 20.0, 20.0, 0.0, 10.0);
    let diamond = prism_of(
        poly(&[[10.0, 0.0], [20.0, 10.0], [10.0, 20.0], [0.0, 10.0]]),
        -1.0,
        11.0,
    );
    let res = op(&square, &diamond, BooleanOp::Subtract);
    assert_eq!(solid_regions(&res), 4);
    near(volume(&res), 2000.0, 1e-9, "four posts");
}

#[test]
fn a_corner_on_an_edge_joins_into_one_piece() {
    let square = rect_prism(0.0, 0.0, 20.0, 20.0, 0.0, 10.0);
    let triangle = prism_of(
        poly(&[[-5.0, -5.0], [25.0, -5.0], [10.0, 20.0]]),
        10.0,
        20.0,
    );
    let diamond = prism_of(
        poly(&[[10.0, 0.0], [20.0, 10.0], [10.0, 20.0], [0.0, 10.0]]),
        10.0,
        20.0,
    );
    for (tool, want) in [(&triangle, 4000.0 + 3750.0), (&diamond, 4000.0 + 2000.0)] {
        let res = op(&square, tool, BooleanOp::Union);
        assert_eq!(solid_regions(&res), 1);
        near(volume(&res), want, 1e-9, "corner on an edge");
    }
}

#[test]
fn a_split_line_ending_past_the_last_chord_still_splits_the_disc() {
    // A disc prism of radius 24.607 centred (18.5, 4.393): the plane y = 0 cuts its bottom
    // cap along a chord, a circular segment on one side. (A cap facing down.)
    let (cy, r) = (4.392_830_461_839_724, 24.607_169_538_160_402);
    let top = disc_prism(18.5, cy, r, 10.0, 20.0);
    let bottom = top
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.loops()
                    .all(|l| l.uses().all(|u| (u.start().point().z - 10.0).abs() < 1e-9))
        })
        .unwrap()
        .id();
    let wall = Surface::Plane(Plane::new(frame([0.0; 3], [0.0, 1.0, 0.0])));
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = split_faces(&top, &[bottom], &[Tool::Surface(&wall)], &mut cx).unwrap();
    assert_eq!(done.body.faces().count(), top.faces().count() + 1);
    let pieces: Vec<FaceId> = done.changes.faces.split_of(bottom).unwrap().pieces.clone();
    assert_eq!(pieces.len(), 2);
    // The segment below y = 0: half angle t with cos t = cy / r; area r^2 (t - sin t cos t).
    let t = (cy / r).acos();
    let seg = r * r * (t - t.sin() * t.cos());
    let mut areas: Vec<f64> = pieces
        .iter()
        .map(|&p| {
            scx_mass::face_area(
                done.body.face(p).unwrap(),
                scx_mass::RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .collect();
    areas.sort_by(f64::total_cmp);
    near(areas[0], seg, 1e-6, "segment");
    near(areas[0] + areas[1], PI * r * r, 1e-6, "whole cap");
}

/// A base of diameter 40 with a boss of diameter 20 touching its rim from inside at (20, 0),
/// and a hole of diameter 10 at (15, 0) touching both rims there, the whole placed at `at`
/// (a turn and a mirror): the hole's volume and the region count for each `(z0, z1,
/// crossed)` hole. Volumes: base 2000 pi, boss 1000 pi, less the hole's 25 pi per mm of the
/// height it crosses.
fn stepped_boss_holes(turn: f64, flip: f64, holes: &[(f64, f64, f64)]) {
    let at = |x: f64, y: f64| {
        [
            x * turn.cos() - flip * y * turn.sin(),
            x * turn.sin() + flip * y * turn.cos(),
        ]
    };
    let circle = |x: f64, r: f64, z0: f64, z1: f64| {
        let c = at(x, 0.0);
        disc_prism(c[0], c[1], r, z0, z1)
    };
    let base = circle(0.0, 20.0, 0.0, 5.0);
    let boss = circle(10.0, 10.0, 5.0, 15.0);
    let stepped = op(&base, &boss, BooleanOp::Union);
    near(volume(&stepped), PI * 3000.0, 1e-6, "base and boss");
    for &(z0, z1, crossed) in holes {
        let what = format!("hole z {z0}..{z1}, turned {turn}, flip {flip}");
        let res = op(&stepped, &circle(15.0, 5.0, z0, z1), BooleanOp::Subtract);
        assert_eq!(solid_regions(&res), 1, "{what}");
        near(
            volume(&res),
            PI * (2000.0 + 1000.0 - 25.0 * crossed),
            1e-6,
            &what,
        );
    }
}

#[test]
fn a_hole_tangent_to_a_stepped_boss_and_its_base_cuts_exactly() {
    // The material on either side of the hole meets along x = 20, y = 0 only (a
    // zero-thickness curved wall). The hole through both, through the boss only, through the
    // base only; then the same turned 30 degrees (the hole through both: the partial holes
    // turned are the next test) and mirrored. The base and boss union is the stacked discs'
    // case (81 §34c).
    let all = [(-1.0, 20.0, 15.0), (6.0, 20.0, 9.0), (-1.0, 4.0, 4.0)];
    stepped_boss_holes(0.0, 1.0, &all);
    stepped_boss_holes(PI / 6.0, 1.0, &all[..1]);
    stepped_boss_holes(0.0, -1.0, &all);
}

#[test]
fn a_hole_tangent_to_a_turned_stepped_boss_cuts_part_way_exactly() {
    stepped_boss_holes(PI / 6.0, 1.0, &[(6.0, 20.0, 9.0), (-1.0, 4.0, 4.0)]);
}

#[test]
fn a_block_pressed_into_a_pins_side_is_intersected_and_cut_exactly() {
    // A pin of radius 4.5 along x, 40 long about the origin; a block x -5..5, y -3..3, z 2..9
    // pressed into its top: the part of the pin in the block is the circle's segment above
    // z = 2 within 3 of the middle, 10 long. The segment: 3 sqrt(R^2 - 9) + R^2 asin(3/R) - 12.
    let r = 4.5_f64;
    let pin = rod([-20.0, 0.0, 0.0], [1.0, 0.0, 0.0], r, 40.0);
    let block = cuboid([-5.0, -3.0, 2.0], [5.0, 3.0, 9.0]);
    let segment = 3.0 * (r * r - 9.0).sqrt() + r * r * (3.0 / r).asin() - 6.0 * 2.0;
    let pressed = 10.0 * segment;
    let shared = op(&pin, &block, BooleanOp::Intersect);
    near(volume(&shared), pressed, 1e-6, "intersect");
    let dented = op(&pin, &block, BooleanOp::Subtract);
    near(volume(&dented), PI * r * r * 40.0 - pressed, 1e-6, "cut");
}

/// The lens's rim grazes the ball along a great circle; the trace's ends there are good to
/// about the square root of the zone, and its ties allow for that (81 §34c).
#[test]
fn a_lens_cut_from_a_dome_leaves_the_integrated_volume() {
    // A quarter ball of radius 25 (z >= 0, y <= 0) cut by a lens extruded along y: the
    // intersection of the cylinder of radius 25 about the y axis and a bore of radius 15 about
    // the line x = 0, z = 20. The rim of the first cylinder only touches the ball. The
    // cut-away part at depth y has the section of the half disc of radius rho =
    // sqrt(625 - y^2) in the bore, the lens area of two circles (rho, 15) 20 apart:
    // volume = integral over y of (pi rho^2 / 2 - lens(rho)).
    let ball25 = ball([0.0; 3], 25.0);
    let wedge = cuboid([-30.0, -30.0, 0.0], [30.0, 0.0, 30.0]);
    let dome = op(&ball25, &wedge, BooleanOp::Intersect);
    let big = rod([0.0, 1.0, 0.0], [0.0, -1.0, 0.0], 25.0, 31.0);
    let bore = rod([0.0, 1.0, 20.0], [0.0, -1.0, 0.0], 15.0, 31.0);
    let lens = op(&big, &bore, BooleanOp::Intersect);
    let cut = op(&dome, &lens, BooleanOp::Subtract);
    let again = op(&dome, &lens, BooleanOp::Subtract);
    assert_eq!(format!("{cut:?}"), format!("{again:?}"));
    let lens_area = |rho: f64| {
        let (r1, r2, d) = (rho, 15.0_f64, 20.0_f64);
        if d >= r1 + r2 {
            return 0.0;
        }
        let a1 = ((d * d + r1 * r1 - r2 * r2) / (2.0 * d * r1))
            .clamp(-1.0, 1.0)
            .acos();
        let a2 = ((d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2))
            .clamp(-1.0, 1.0)
            .acos();
        r1 * r1 * (a1 - a1.sin() * a1.cos()) + r2 * r2 * (a2 - a2.sin() * a2.cos())
    };
    let n = 200_000;
    let dy = 25.0 / f64::from(n);
    let want: f64 = (0..n)
        .map(|i| {
            let y = (f64::from(i) + 0.5) * dy;
            let rho2 = 625.0 - y * y;
            (PI * rho2 / 2.0 - lens_area(rho2.sqrt())) * dy
        })
        .sum();
    assert_eq!(solid_regions(&cut), 1);
    // The mass estimate to 1e-6 (the shell enclosure takes half a minute here).
    let got = scx_mass::volume(
        &cut,
        scx_mass::RelAccuracy::new(1e-6).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    near(got.value, want, 1e-4, "dome less the lens");
}

#[test]
fn a_diamond_hole_with_a_corner_on_a_stepped_side_leaves_one_piece() {
    // A block 40 x 40 x 5 with a boss x 10..40, y 10..30 up to 15, and a diamond hole whose
    // corner (40, 20) lies on the boss's and the block's common side: the material goes
    // round the hole. 8000 + 6000 less the diamond's area 50 over the 15 it crosses.
    let block = rect_prism(0.0, 0.0, 40.0, 40.0, 0.0, 5.0);
    let boss = rect_prism(10.0, 10.0, 40.0, 30.0, 5.0, 15.0);
    let stepped = op(&block, &boss, BooleanOp::Union);
    let diamond = prism_of(
        poly(&[[30.0, 20.0], [35.0, 15.0], [40.0, 20.0], [35.0, 25.0]]),
        -1.0,
        20.0,
    );
    let res = op(&stepped, &diamond, BooleanOp::Subtract);
    assert_eq!(solid_regions(&res), 1);
    near(
        volume(&res),
        8000.0 + 6000.0 - 50.0 * 15.0,
        1e-6,
        "diamond hole",
    );
}
