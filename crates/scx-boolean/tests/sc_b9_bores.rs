// Written for solidcorex. Apache-2.0.
//! SolidCraft boolean tests on blocks, bores and balls (PF3018 batch B9), restated as the
//! booleans they call and judged against closed forms, the Full check and the result's
//! lineage:
//!
//! - two equal bores crossing in a block (`kernel-solidcore/src/issue_788_tests.rs`, #788);
//! - a barrel joined between the sides of a leaf (`join_between_caps_tests.rs`);
//! - stepped cuts touching along a line (`pinch_tests.rs`);
//! - a block and a ball pressed into a pin's side (`seam_faces_tests.rs`). SolidCraft reads
//!   the pin back from STEP so its round face is one whole turn bounded by one loop that runs
//!   along its seam twice; testkit's cylinder is built that way already (its wall's loop runs
//!   along the bottom rim, up the seam, along the top rim and down the seam).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Done, PlainCx, Scratch};
use scx_brep::{Brep, Document, Entity, FaceId, Operand, Origin};
use scx_check::{Class, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder, sphere};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A frame at `o` with z axis `z` (any x square to it).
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
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    block(&frame(lo, [0.0, 0.0, 1.0]), size, &Document::default())
        .unwrap()
        .body
}

/// A cylinder of radius `r` along `axis` from `start`, `length` long.
fn rod(start: [f64; 3], axis: [f64; 3], r: f64, length: f64) -> Brep {
    cylinder(&frame(start, axis), mm(r), mm(length), &Document::default())
        .unwrap()
        .body
}

fn try_run(a: &Brep, b: &Brep, op: BooleanOp) -> Done<scx_boolean::NoItems> {
    boolean(a, b, op, &mut PlainCx::new().cx(&Document::default()))
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    try_run(a, b, op).body
}

fn volume(b: &Brep) -> f64 {
    let (mut s, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut s,
        &mut budget,
        &stop,
    )
    .unwrap()
    .value
}

fn within(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got} vs {want}"
    );
}

/// `b` checks (Full) clean as solids; the number of shells of its solid regions.
fn clean_solid(b: &Brep, what: &str) -> usize {
    let doc = Document::default();
    let r = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(r.class, Class::Solid, "{what}: {r:?}");
    assert!(r.list.is_empty() && r.undecided.is_empty(), "{what}: {r:?}");
    b.regions()
        .filter(|g| g.is_solid())
        .map(|g| g.shells().count())
        .sum()
}

// ---------------------------------------------------------------------------------------
// Two bores of one radius crossing in a block (#788).

const SIDE: f64 = 45.0;

/// The block `[-22.5, 22.5]^3`.
fn the_block() -> Brep {
    let h = SIDE / 2.0;
    cuboid([-h; 3], [h; 3])
}

/// A bore of radius `r` along `axis` through `centre`, `length` long and centred there.
fn bore(centre: [f64; 3], axis: [f64; 3], r: f64, length: f64) -> Brep {
    let start = [0, 1, 2].map(|i| centre[i] - axis[i] * length / 2.0);
    rod(start, axis, r, length)
}

const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];

/// Block less two perpendicular bores through its middle: each takes `pi r^2 L`, and the
/// Steinmetz solid they share, `16 r^3 / 3`, is counted twice.
fn expected_perpendicular(r: f64) -> f64 {
    SIDE * SIDE * SIDE - 2.0 * PI * r * r * SIDE + 16.0 * r * r * r / 3.0
}

/// SolidCraft's `equal_bores_crossing_along_every_axis_pair` (`crates/kernel-solidcore/src/
/// issue_788_tests.rs`): the block bored along one axis then along another, every ordered
/// pair of the five SolidCraft lists, each against the closed form and Full-clean.
#[test]
fn equal_bores_crossing_along_every_axis_pair() {
    let r = 10.0;
    let want = expected_perpendicular(r);
    for (first, second) in [(X, Y), (Y, X), (X, Z), (Z, X), (Y, Z)] {
        let what = format!("{first:?} then {second:?}");
        let one = run(
            &the_block(),
            &bore([0.0; 3], first, r, 60.0),
            BooleanOp::Subtract,
        );
        let body = run(&one, &bore([0.0; 3], second, r, 60.0), BooleanOp::Subtract);
        within(volume(&body), want, 1e-7, &what);
        assert_eq!(clean_solid(&body, &what), 1, "{what}: shells");
    }
}

/// SolidCraft's `equal_bores_crossing_off_the_middle_of_the_block` (`issue_788_tests.rs`):
/// both axes meet at `(3, -2, 5)`, so the touching points are not at the block's centre; the
/// bores leave the block through its faces and share a Steinmetz solid inside it.
#[test]
fn equal_bores_crossing_off_the_middle_of_the_block() {
    let r = 8.0;
    let c = [3.0, -2.0, 5.0];
    let one = run(&the_block(), &bore(c, Z, r, 60.0), BooleanOp::Subtract);
    let body = run(&one, &bore(c, Y, r, 80.0), BooleanOp::Subtract);
    let removed = PI * r * r * SIDE * 2.0 - 16.0 * r * r * r / 3.0;
    within(
        volume(&body),
        SIDE * SIDE * SIDE - removed,
        1e-7,
        "off centre",
    );
    assert_eq!(clean_solid(&body, "off centre"), 1);
}

/// SolidCraft's `the_result_keeps_a_history_over_the_operands_as_given` (`issue_788_tests.rs`):
/// the second cut's result traces every face to the operands as given: a face kept from the
/// bored block keeps its id, a new face names a face of the bored block it is a piece of, or
/// the cutting bore's face (operand 1) it came from, and some face comes from the bore.
#[test]
fn the_result_keeps_a_history_over_the_operands_as_given() {
    let r = 10.0;
    let one = run(
        &the_block(),
        &bore([0.0; 3], Z, r, 60.0),
        BooleanOp::Subtract,
    );
    let tool = bore([0.0; 3], Y, r, 60.0);
    let done = try_run(&one, &tool, BooleanOp::Subtract);
    let a: Vec<FaceId> = one.faces().map(scx_brep::Face::id).collect();
    let b: Vec<FaceId> = tool.faces().map(scx_brep::Face::id).collect();
    let mut from_tool = 0;
    for f in done.body.faces().map(scx_brep::Face::id) {
        match done.changes.faces.origins(f) {
            None => assert!(a.contains(&f), "face {f:?} is neither kept nor new"),
            Some(o) => {
                assert!(!o.as_slice().is_empty(), "new face {f:?} has no origin");
                for origin in o {
                    match *origin {
                        Origin::Face(g) => assert!(a.contains(&g), "{f:?} from {g:?}"),
                        Origin::Operand(op, Entity::Face(g)) => {
                            assert_eq!(op, Operand::from_raw(1), "{f:?}");
                            assert!(b.contains(&g), "{f:?} from the tool's {g:?}");
                            from_tool += 1;
                        }
                        other => panic!("face {f:?}: origin {other:?}"),
                    }
                }
            }
        }
    }
    assert!(from_tool > 0, "the bore's wall is in the result");
}

/// SolidCraft's `faces_split_for_the_crossing_leave_the_operands_alone` (`issue_788_tests.rs`):
/// the second cut reads the bored block and leaves it as it was, face for face and to the bit
/// in volume.
#[test]
fn faces_split_for_the_crossing_leave_the_operands_alone() {
    let r = 10.0;
    let one = run(
        &the_block(),
        &bore([0.0; 3], Z, r, 60.0),
        BooleanOp::Subtract,
    );
    let (faces, edges, before) = (one.faces().len(), one.edges().len(), volume(&one));
    let _ = run(&one, &bore([0.0; 3], Y, r, 60.0), BooleanOp::Subtract);
    assert_eq!(one.faces().len(), faces);
    assert_eq!(one.edges().len(), edges);
    assert_eq!(volume(&one).to_bits(), before.to_bits());
}

// ---------------------------------------------------------------------------------------
// A barrel between the sides of a leaf (#827 without its fillets).

/// SolidCraft's `a_barrel_between_the_sides_of_a_leaf_joins_exactly` (`crates/kernel-solidcore/
/// src/join_between_caps_tests.rs`): a `40 x 20 x 6` plate (z 5 to 11) with a `14 x 10 x 6`
/// leaf under its back edge, 1 into it (5500), joined to barrels along x whose axis is the
/// leaf's back bottom edge (y 20, z 0): radius 5 (its top meets the plate's back edge) and
/// 4.9, ends flush with both of the leaf's sides, with one, and running on past both. A
/// quarter of the barrel lies in the leaf where the leaf is. Each join is one solid of one
/// shell, Full-clean, `5500 + pi r^2 (L - inside / 4)`, and every vertex lies on a level along
/// x of the plate, the leaf or the barrel.
#[test]
fn a_barrel_between_the_sides_of_a_leaf_joins_exactly() {
    let plate = cuboid([0.0, 0.0, 5.0], [40.0, 20.0, 11.0]);
    let leaf = cuboid([10.0, 10.0, 0.0], [24.0, 20.0, 6.0]);
    let part = run(&plate, &leaf, BooleanOp::Union);
    within(volume(&part), 5500.0, 1e-9, "plate with leaf");
    for (r, x0, x1) in [
        (5.0, 10.0, 24.0),
        (4.9, 10.0, 24.0),
        (5.0, 10.0, 23.0),
        (5.0, 8.5, 25.5),
    ] {
        let what = format!("radius {r}, x {x0} to {x1}");
        let barrel = rod([x0, 20.0, 0.0], X, r, x1 - x0);
        let joined = run(&part, &barrel, BooleanOp::Union);
        assert_eq!(clean_solid(&joined, &what), 1, "{what}: shells");
        let inside = (x1.min(24.0) - x0.max(10.0)) / 4.0;
        let want = 5500.0 + PI * r * r * (x1 - x0 - inside);
        within(volume(&joined), want, 1e-7, &what);
        for p in joined.vertices().map(scx_brep::Vertex::point) {
            assert!(
                [0.0, 10.0, 24.0, 40.0, x0, x1]
                    .iter()
                    .any(|x| (p.x - x).abs() < 1e-9),
                "{what}: a vertex at {p:?}"
            );
        }
    }
}

// ---------------------------------------------------------------------------------------
// Stepped cuts touching along a line.

/// `integral of sqrt(625 - u^2) du`, the antiderivative.
fn arc_area(u: f64) -> f64 {
    u / 2.0 * (625.0 - u * u).sqrt() + 312.5 * fmath::asin(u / 25.0)
}

/// SolidCraft's `stepped_cuts_touching_along_a_line_keep_their_pieces` (`crates/
/// kernel-solidcore/src/pinch_tests.rs`), its second half: a diamond hole with a corner on the
/// side of a stepped block (`40 x 40 x 5` with a `30 x 20 x 10` boss on it) is one solid of one
/// shell, the material round the hole, `8000 + 6000 - 50 * 15`. Full-clean. The first half
/// (posts touching along a line) is [`stepped_cuts_touching_along_a_line_keep_their_posts`].
#[test]
fn stepped_cuts_touching_along_a_line_keep_their_pieces() {
    let block1 = cuboid([0.0; 3], [40.0, 40.0, 5.0]);
    let boss = cuboid([10.0, 10.0, 5.0], [40.0, 30.0, 15.0]);
    let stepped = run(&block1, &boss, BooleanOp::Union);
    // The diamond (30, 20), (35, 15), (40, 20), (35, 25): a square of side 5 sqrt 2 turned
    // 45 degrees about (35, 20), from z -1 to 20.
    let turned = Frame::new(
        Point3::new(35.0, 15.0, -1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 1.0, 0.0),
    )
    .unwrap();
    let side = mm(50.0f64.sqrt());
    let diamond = block(&turned, [side, side, mm(21.0)], &Document::default())
        .unwrap()
        .body;
    let res = run(&stepped, &diamond, BooleanOp::Subtract);
    within(volume(&res), 8000.0 + 6000.0 - 50.0 * 15.0, 1e-9, "diamond");
    assert_eq!(clean_solid(&res, "diamond"), 1, "diamond: shells");
}

/// SolidCraft's `stepped_cuts_touching_along_a_line_keep_their_pieces`, its first half: a
/// `31 x 29 x 10` block with a `25 x 9 x 10` step on its back (y 20 to 29, z 10 to 20) less a
/// disc of radius 25 about `(18.5, 4)` tangent to the back side from inside: two posts meeting
/// only along the line `x = 18.5, y = 29`. Each column at `x` keeps
/// `25 - sqrt(625 - (x - 18.5)^2)` of depth (the disc covers `y <= 0` there), 20 high for
/// `x < 25` and 10 beyond: the closed form of that integral. Full-clean: two solids sharing
/// the line, one edge of four fins (`PF3057`, ruling B of 12-12; the pin's answer).
#[test]
fn stepped_cuts_touching_along_a_line_keep_their_posts() {
    let block0 = cuboid([0.0; 3], [31.0, 29.0, 10.0]);
    let back = cuboid([0.0, 20.0, 10.0], [25.0, 29.0, 20.0]);
    let stepped = run(&block0, &back, BooleanOp::Union);
    let tool = rod([18.5, 4.0, -1.0], Z, 25.0, 22.0);
    let res = run(&stepped, &tool, BooleanOp::Subtract);
    let kept = |a: f64, b: f64| 25.0 * (b - a) - (arc_area(b - 18.5) - arc_area(a - 18.5));
    let want = 20.0 * kept(0.0, 25.0) + 10.0 * kept(25.0, 31.0);
    within(volume(&res), want, 1e-7, "posts");
    assert_eq!(clean_solid(&res, "posts"), 2, "posts: shells");
    assert_eq!(
        res.edges().filter(|e| e.fins().len() == 4).count(),
        1,
        "posts: one edge of four fins"
    );
    assert!(res.removed().is_empty(), "posts: nothing opened");
}

// ---------------------------------------------------------------------------------------
// A pin's whole-turn side pressed by a block and a ball.

const R: f64 = 4.5;

/// A pin of radius `R` along x, 40 long, centred on the origin.
fn pin() -> Brep {
    rod([-20.0, 0.0, 0.0], X, R, 40.0)
}

/// SolidCraft's `a_block_pressed_into_a_read_pins_side_is_intersected_and_cut_exactly`
/// (`crates/kernel-solidcore/src/seam_faces_tests.rs`): a `10 x 6` block from 2 above the
/// pin's axis up; the pin inside it is the circle's segment above 2 and within 3 of the middle,
/// `3 sqrt(R^2 - 9) + R^2 asin(3 / R) - 12`, 10 long. Intersect and subtract against it, both
/// Full-clean, and the dented pin's round face is a piece of the pin's.
#[test]
fn a_block_pressed_into_a_read_pins_side_is_intersected_and_cut_exactly() {
    let (pin, block0) = (pin(), cuboid([-5.0, -3.0, 2.0], [5.0, 3.0, 9.0]));
    let segment = 3.0 * (R * R - 9.0).sqrt() + R * R * fmath::asin(3.0 / R) - 6.0 * 2.0;
    let want = 10.0 * segment;
    let shared = run(&pin, &block0, BooleanOp::Intersect);
    within(volume(&shared), want, 1e-7, "shared");
    clean_solid(&shared, "shared");
    let dented = try_run(&pin, &block0, BooleanOp::Subtract);
    within(
        volume(&dented.body),
        PI * R * R * 40.0 - want,
        1e-7,
        "dented",
    );
    assert_eq!(clean_solid(&dented.body, "dented"), 1);
    let wall = pin
        .faces()
        .find(|f| !matches!(f.surface(), scx_surface::Surface::Plane(_)))
        .unwrap()
        .id();
    let carried = dented.body.faces().any(|f| {
        f.id() == wall
            || dented
                .changes
                .faces
                .origins(f.id())
                .is_some_and(|o| o.contains(Origin::Face(wall)))
    });
    assert!(carried, "the pin's round face carries over");
}

/// The area two discs of radii `a` and `b` with centres `d` apart share.
fn lens(a: f64, b: f64, d: f64) -> f64 {
    if d >= a + b {
        return 0.0;
    }
    if d <= (a - b).abs() {
        let m = a.min(b);
        return PI * m * m;
    }
    let ca = ((d * d + a * a - b * b) / (2.0 * d * a)).clamp(-1.0, 1.0);
    let cb = ((d * d + b * b - a * a) / (2.0 * d * b)).clamp(-1.0, 1.0);
    let k = (-d + a + b) * (d + a - b) * (d - a + b) * (d + a + b);
    a * a * fmath::acos(ca) + b * b * fmath::acos(cb) - 0.5 * k.max(0.0).sqrt()
}

/// SolidCraft's `a_ball_pressed_into_a_read_pins_side_matches_the_built_pin`
/// (`seam_faces_tests.rs`): a ball of radius 3 about `(3, 1, 5.5)` pressed into the pin's
/// side. SolidCraft compares the read pin with the built one; here there is one pin, judged
/// against truth: the slice at `x` is the lens of the ball's disc (radius
/// `sqrt(9 - (x - 3)^2)` about `(1, 5.5)`) and the pin's (radius `R` about the axis), its area
/// closed, integrated over `x = 3 + 3 sin t` by composite Gauss-Legendre (the
/// substitution takes the square root at the ball's poles away).
#[test]
fn a_ball_pressed_into_a_read_pins_side_matches_the_built_pin() {
    let ball = sphere(&frame([3.0, 1.0, 5.5], Z), mm(3.0), &Document::default())
        .unwrap()
        .body;
    let d = (1.0f64 + 5.5 * 5.5).sqrt();
    let slice = |t: f64| {
        let c = fmath::cos(t);
        lens(3.0 * c, R, d) * 3.0 * c
    };
    // The discs meet where `3 cos t > d - R`: five-point Gauss-Legendre on 256 panels over
    // that range of `t`.
    let top = fmath::acos((d - R) / 3.0);
    let nodes = [
        (0.0, 128.0 / 225.0),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (0.906_179_845_938_664, 0.236_926_885_056_189_1),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
    ];
    let n = 256;
    let h = 2.0 * top / f64::from(n);
    let mut want = 0.0;
    for i in 0..n {
        let m = -top + h * (f64::from(i) + 0.5);
        for (x, w) in nodes {
            want += w * h / 2.0 * slice(m + x * h / 2.0);
        }
    }
    let shared = run(&pin(), &ball, BooleanOp::Intersect);
    within(volume(&shared), want, 1e-6, "ball in the pin");
    clean_solid(&shared, "ball in the pin");
}
