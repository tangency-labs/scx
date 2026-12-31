// Written for solidcorex. Apache-2.0.
//! A pattern of a pocket, hole or boss picked by some of its faces (issue #2671). The plate is
//! 120 x 120 x 10 with its middle on the Z axis, so 144000; every volume wanted is worked out by
//! hand from it and the size of one pocket or boss.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_local::{ClosingError, WhyOpen, closing_faces};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_prismatic::{
    Depth, FeatureError, Featured, Hole, Layout, Op, Pattern, PatternCause, Seed, Shape, Skip,
    Spacing, faces_tool, hole, pattern,
};

const PLATE: f64 = 144_000.0;

fn doc() -> Document {
    Document::default()
}

fn p3(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let f = Frame::new(p3(lo), Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    scx_make::block(&f, size, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn cylinder(base: [f64; 3], r: f64, h: f64) -> Brep {
    let f = Frame::new(p3(base), Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let (r, h) = (Length::from_mm(r), Length::from_mm(h));
    scx_make::cylinder(&f, r, h, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn join(a: &Brep, b: &Brep) -> Brep {
    boolean(a, b, BooleanOp::Union, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn plate() -> Brep {
    block([-60.0, -60.0, 0.0], [60.0, 60.0, 10.0])
}

/// The issue's plate: a pocket 10 x 20 x 4 at x 35 to 45.
fn pocketed() -> Brep {
    cut(&plate(), &block([35.0, -10.0, 6.0], [45.0, 10.0, 14.0]))
}

fn at(b: &Brep, p: [f64; 3]) -> FaceId {
    match scx_bodyq::classify_point(b, p3(p), &mut Budget::unlimited(), &Stop::new()).unwrap() {
        scx_bodyq::PointClass::On(Entity::Face(f)) => f,
        other => panic!("{p:?} is not on one face: {other:?}"),
    }
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    mass(b, &spec, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .volume
}

fn near(what: &str, got: f64, want: f64) {
    assert!((got - want).abs() <= 1e-9 * want, "{what}: {got} != {want}");
}

const ROUND: Layout<'static> = Layout::Circular {
    origin: Point3::ORIGIN,
    axis: Vec3::new(0.0, 0.0, 1.0),
    count: 4,
    spacing: Spacing::Fill,
};

fn row(step: [f64; 3], count: u32) -> Layout<'static> {
    Layout::Linear {
        step: Vec3::new(step[0], step[1], step[2]),
        count,
    }
}

fn run(
    body: &Brep,
    faces: &[FaceId],
    layout: Layout<'_>,
) -> Result<Featured<Skip>, FeatureError<PatternCause>> {
    let p = Pattern {
        seed: Seed::Faces(faces),
        layout,
    };
    pattern(body, &p, &mut PlainCx::new().cx(&doc()))
}

/// The pattern of the faces at `picks` has the volume `want`, is clean under the full check and
/// says each of the `added` faces it took along, which are the ones [`closing_faces`] names.
fn repeats(
    what: &str,
    body: &Brep,
    picks: &[[f64; 3]],
    layout: Layout<'_>,
    added: usize,
    want: f64,
) {
    let picks: Vec<FaceId> = picks.iter().map(|&p| at(body, p)).collect();
    let named = closing_faces(body, &picks, &mut PlainCx::new().cx(&doc()))
        .unwrap_or_else(|e| panic!("{what}: {e}"))
        .added;
    assert_eq!(named.len(), added, "{what}: {named:?}");
    let done = run(body, &picks, layout).unwrap_or_else(|e| panic!("{what}: {e}"));
    let made = done.body.body();
    near(what, volume(made), want);
    let r = scx_check::check(made, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
    let by = *picks.iter().min().unwrap();
    let said: Vec<FaceId> = done
        .report
        .warnings
        .iter()
        .filter(|w| w.kind == WarningKind::TakenToClose { by })
        .map(|w| match w.entity {
            Entity::Face(f) => f,
            other => panic!("{what}: {other:?}"),
        })
        .collect();
    assert_eq!(said, named, "{what}");
}

fn why(body: &Brep, picks: &[[f64; 3]], layout: Layout<'_>) -> PatternCause {
    let picks: Vec<FaceId> = picks.iter().map(|&p| at(body, p)).collect();
    match run(body, &picks, layout) {
        Err(FeatureError::Op { cause, .. }) => cause,
        Err(e) => panic!("{e}"),
        Ok(d) => panic!("built {}", volume(d.body.body())),
    }
}

fn open(body: &Brep, picks: &[[f64; 3]]) -> WhyOpen {
    match why(body, picks, ROUND) {
        PatternCause::Faces(ClosingError::Open { why, .. }) => why,
        other => panic!("{other:?}"),
    }
}

/// The issue's own example, 144000 - 4 x 800, and the same pocket in a row and mirrored.
#[test]
fn a_pocket_picked_by_its_floor_is_repeated_whole() {
    let b = pocketed();
    let floor = [[40.0, 0.0, 6.0]];
    repeats("round", &b, &floor, ROUND, 4, 140_800.0);
    repeats(
        "row",
        &b,
        &floor,
        row([-20.0, 0.0, 0.0], 3),
        4,
        PLATE - 2400.0,
    );
    let mirror = Layout::Mirror {
        origin: Point3::ORIGIN,
        normal: Vec3::new(3.0, 0.0, 0.0),
    };
    let off = cut(&plate(), &block([35.0, 20.0, 6.0], [45.0, 40.0, 14.0]));
    repeats(
        "mirror",
        &off,
        &[[40.0, 30.0, 6.0]],
        mirror,
        4,
        PLATE - 1600.0,
    );
    let floor = [at(&off, [40.0, 30.0, 6.0])];
    let done = run(&off, &floor, mirror).unwrap();
    // the image is over the plane, not turned about the axis
    at(done.body.body(), [-40.0, 30.0, 6.0]);
}

/// Any face of the pocket says the pocket, and all five picked say nothing.
#[test]
fn a_wall_takes_the_rest_and_a_whole_pick_takes_nothing() {
    let b = pocketed();
    repeats("wall", &b, &[[35.0, 0.0, 8.0]], ROUND, 4, 140_800.0);
    let all = [
        [40.0, 0.0, 6.0],
        [35.0, 0.0, 8.0],
        [45.0, 0.0, 8.0],
        [40.0, -10.0, 8.0],
        [40.0, 10.0, 8.0],
    ];
    repeats("all", &b, &all, ROUND, 0, 140_800.0);
}

/// Four bosses 10 x 20 x 4 on the plate; a round one of radius 5, 4 high, by its top.
#[test]
fn a_boss_picked_by_its_top_is_joined() {
    let b = join(&plate(), &block([35.0, -10.0, 10.0], [45.0, 10.0, 14.0]));
    repeats("box", &b, &[[40.0, 0.0, 14.0]], ROUND, 4, PLATE + 3200.0);
    let b = join(&plate(), &cylinder([40.0, 0.0, 10.0], 5.0, 4.0));
    repeats(
        "round",
        &b,
        &[[41.0, 0.0, 14.0]],
        ROUND,
        1,
        PLATE + 400.0 * PI,
    );
}

/// Blind, radius 5 and 4 deep: 100 pi each. Counterbored through, radius 5 for 4 and 2.5 for 6:
/// 137.5 pi each, by the step as by the wide wall, whose own ring alone would leave a post.
#[test]
fn a_hole_is_repeated_whole() {
    let b = cut(&plate(), &cylinder([40.0, 0.0, 6.0], 5.0, 8.0));
    repeats(
        "floor",
        &b,
        &[[41.0, 0.0, 6.0]],
        ROUND,
        1,
        PLATE - 400.0 * PI,
    );
    repeats(
        "wall",
        &b,
        &[[40.0, 5.0, 8.0]],
        ROUND,
        1,
        PLATE - 400.0 * PI,
    );
    let drill = Hole {
        at: Frame::new(
            p3([40.0, 0.0, 10.0]),
            Vec3::new(0.0, 0.0, -1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        shape: Shape::Counterbore {
            diameter: 5.0,
            bore_diameter: 10.0,
            bore_depth: 4.0,
        },
        depth: Depth::Through,
    };
    let b = hole(&plate(), &drill, &mut PlainCx::new().cx(&doc())).unwrap();
    let b = b.body.body();
    repeats("step", b, &[[40.0, 4.0, 6.0]], ROUND, 2, PLATE - 550.0 * PI);
    repeats(
        "wide wall",
        b,
        &[[40.0, 5.0, 8.0]],
        ROUND,
        2,
        PLATE - 550.0 * PI,
    );
}

/// A pocket whose long walls are rounded into the floor with radius 1: 800 less 2 x 20 x (1 -
/// pi / 4), so 760 + 10 pi each.
#[test]
fn a_pocket_rounded_into_its_floor_is_repeated_whole() {
    let low = block([36.0, -10.0, 6.0], [44.0, 10.0, 14.0]);
    let high = block([35.0, -10.0, 7.0], [45.0, 10.0, 14.0]);
    let along = |x: f64| {
        let f = Frame::new(
            p3([x, -10.0, 7.0]),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let (r, h) = (Length::from_mm(1.0), Length::from_mm(20.0));
        scx_make::cylinder(&f, r, h, &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    };
    let tool = join(&join(&join(&low, &high), &along(36.0)), &along(44.0));
    let b = cut(&plate(), &tool);
    let one = 760.0 + 10.0 * PI;
    near("one", volume(&b), PLATE - one);
    repeats(
        "floor",
        &b,
        &[[40.0, 0.0, 6.0]],
        ROUND,
        6,
        PLATE - 4.0 * one,
    );
}

/// Walls that lean in run on under the floor and close there, 24.4 deeper: the pocket is meant,
/// not that. Its floor is 10 x 10, its mouth 18 x 18, 4 deep: 4 / 3 x (100 + 324 + 180).
#[test]
fn a_pocket_with_leaning_walls_is_not_made_deeper() {
    let ring =
        |h: f64, z: f64| [[-h, -h], [h, -h], [h, h], [-h, h]].map(|[x, y]| p3([40.0 + x, y, z]));
    let corners = [ring(5.0, 6.0), ring(9.0, 10.0)].concat();
    let faces: [&[usize]; 6] = [
        &[3, 2, 1, 0],
        &[4, 5, 6, 7],
        &[0, 1, 5, 4],
        &[1, 2, 6, 5],
        &[2, 3, 7, 6],
        &[3, 0, 4, 7],
    ];
    let faces: Vec<Vec<usize>> = faces.iter().map(|f| f.to_vec()).collect();
    let tool = scx_make::polyhedron(&corners, &faces, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let b = cut(&plate(), &tool);
    let one = 4.0 / 3.0 * 604.0;
    repeats(
        "floor",
        &b,
        &[[40.0, 0.0, 6.0]],
        ROUND,
        4,
        PLATE - 4.0 * one,
    );
}

/// An island 4 x 6 x 3 in the pocket goes with the pocket's floor (800 - 72 each). By its own top
/// it is the island alone, joined again beside itself.
#[test]
fn an_island_goes_with_its_pocket_and_alone_by_its_top() {
    let b = join(&pocketed(), &block([38.0, -9.0, 6.0], [42.0, -3.0, 9.0]));
    repeats(
        "floor",
        &b,
        &[[40.0, 5.0, 6.0]],
        ROUND,
        9,
        PLATE - 4.0 * 728.0,
    );
    let top = [[40.0, -6.0, 9.0]];
    repeats(
        "top",
        &b,
        &top,
        row([0.0, 8.0, 0.0], 2),
        4,
        PLATE - 800.0 + 144.0,
    );
}

/// Two pockets 10 x 10 x 4 with a wall 1 thick between them. Where the wall is as high as the
/// plate each is a pocket; where it is 2 lower they are one, 400 + 400 + 1 x 10 x 2.
#[test]
fn pockets_beside_a_shared_wall() {
    let two = cut(
        &cut(&plate(), &block([29.0, -5.0, 6.0], [39.0, 5.0, 14.0])),
        &block([40.0, -5.0, 6.0], [50.0, 5.0, 14.0]),
    );
    let floor = [[45.0, 0.0, 6.0]];
    let up = row([0.0, 20.0, 0.0], 2);
    repeats("full wall", &two, &floor, up, 4, PLATE - 1200.0);
    let one = cut(&two, &block([39.0, -5.0, 8.0], [40.0, 5.0, 14.0]));
    repeats("low wall", &one, &floor, up, 8, PLATE - 1640.0);
}

/// A boss 8 wide and 10 high on a round shaft (radius 30) by its top, its foot on the curved wall:
/// four of what one adds, wherever it stands to the shaft's seam, on it (0 round) too.
#[test]
fn a_boss_on_a_shaft_picked_by_its_top() {
    let shaft = cylinder([0.0, 0.0, 0.0], 30.0, 120.0);
    // over the arc across 8: 35 x 8 less the shaft's own slice
    let slice = 4.0 * 884.0_f64.sqrt() + 900.0 * scx_num::fmath::asin(4.0 / 30.0);
    let want = 108_000.0 * PI + 40.0 * (280.0 - slice);
    for turn in [0.0, 0.1, 0.6131, 1.0, PI / 2.0, PI, 6.2] {
        let (s, c) = scx_num::fmath::sin_cos(turn);
        let on = |x: f64, y: f64, z: f64| [x * c - y * s, x * s + y * c, z];
        let f = Frame::new(
            p3(on(20.0, -4.0, 50.0)),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(c, s, 0.0),
        )
        .unwrap();
        let size = [15.0, 8.0, 10.0].map(Length::from_mm);
        let boss = scx_make::block(&f, size, &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body;
        let b = join(&shaft, &boss);
        let what = format!("turned {turn}");
        repeats(&what, &b, &[on(35.0, 0.0, 55.0)], ROUND, 4, want);
    }
}

#[test]
fn what_is_not_clear_is_refused_by_name() {
    // the floor of a pocket open at the plate's side
    let b = cut(&plate(), &block([50.0, -10.0, 6.0], [70.0, 10.0, 14.0]));
    assert_eq!(open(&b, &[[55.0, 0.0, 6.0]]), WhyOpen::RunsOut);
    // a boss that covers most of the plate may as well be the part
    let b = join(&plate(), &block([-50.0, -50.0, 10.0], [50.0, 50.0, 14.0]));
    assert_eq!(open(&b, &[[0.0, 0.0, 14.0]]), WhyOpen::TooLarge);
    // an inner wall of an L-shaped pocket: the other walls and the floor would still stand
    let b = cut(
        &cut(&plate(), &block([20.0, 0.0, 6.0], [40.0, 8.0, 14.0])),
        &block([20.0, 8.0, 6.0], [28.0, 20.0, 14.0]),
    );
    assert_eq!(open(&b, &[[34.0, 8.0, 8.0]]), WhyOpen::RestStands);
}

#[test]
fn a_copy_that_would_be_sealed_in_or_stand_apart_is_refused() {
    // a blind hole in the pocket's floor, copied past the pocket
    let b = cut(&pocketed(), &cylinder([40.0, 0.0, 3.0], 2.0, 4.0));
    let deep = [[41.0, 0.0, 3.0]];
    assert!(matches!(why(&b, &deep, ROUND), PatternCause::Buried));
    // within the pocket it is right: 800 + 2 x 12 pi
    let along = row([0.0, 6.0, 0.0], 2);
    repeats("inside", &b, &deep, along, 1, PLATE - 800.0 - 24.0 * PI);
    let b = join(&plate(), &block([35.0, -10.0, 10.0], [45.0, 10.0, 14.0]));
    let far = row([100.0, 0.0, 0.0], 2);
    assert!(matches!(
        why(&b, &[[40.0, 0.0, 14.0]], far),
        PatternCause::Apart
    ));
    // a hollow post whose hole goes on into the plate is both a boss and a recess
    let post = join(&plate(), &cylinder([40.0, 0.0, 10.0], 5.0, 6.0));
    let b = cut(&post, &cylinder([40.0, 0.0, 5.0], 2.0, 20.0));
    assert!(matches!(
        why(&b, &[[43.5, 0.0, 16.0]], ROUND),
        PatternCause::Mixed
    ));
}

/// The solid itself, for a caller that lays its copies out itself.
#[test]
fn the_solid_the_faces_stand_for() {
    let b = pocketed();
    let floor = [at(&b, [40.0, 0.0, 6.0])];
    let t = faces_tool(&b, &floor, &mut PlainCx::new().cx(&doc())).unwrap();
    near("space", volume(&t.tool), 800.0);
    assert_eq!((t.op, t.added.len()), (Op::Cut, 4));
}

/// Pockets from a hundredth to 20 wide and from a thousandth deep to a thousandth short of
/// through: the four copies take four times the pocket.
#[test]
fn a_pocket_of_any_size_is_repeated_by_its_floor() {
    for wide in [0.01, 0.5, 3.0, 20.0] {
        for long in [0.01, 2.0, 30.0] {
            for deep in [0.001, 0.1, 5.0, 9.999] {
                let (x, y) = (0.5 * wide, 0.5 * long);
                let lo = [35.0 - x, -y, 10.0 - deep];
                let b = cut(&plate(), &block(lo, [35.0 + x, y, 14.0]));
                let what = format!("{wide} x {long} x {deep}");
                let want = PLATE - 4.0 * wide * long * deep;
                repeats(&what, &b, &[[35.0, 0.0, 10.0 - deep]], ROUND, 4, want);
            }
        }
    }
}

/// A hole is mirrored as it is; a pocket made from a sketch is not turned over in silence.
#[test]
fn a_mirror_takes_a_hole_and_refuses_a_sketch() {
    use scx_num::vector2d::Point2;
    let down = |x: f64| {
        let (z, x_dir) = (Vec3::new(0.0, 0.0, -1.0), Vec3::new(1.0, 0.0, 0.0));
        Frame::new(p3([x, 5.0, 10.0]), z, x_dir).unwrap()
    };
    let mirror = Layout::Mirror {
        origin: Point3::ORIGIN,
        normal: Vec3::new(1.0, 0.0, 0.0),
    };
    let seed = Seed::Hole(Hole {
        at: down(30.0),
        shape: Shape::Simple { diameter: 6.0 },
        depth: Depth::Through,
    });
    let p = Pattern {
        seed,
        layout: mirror,
    };
    let made = pattern(&plate(), &p, &mut PlainCx::new().cx(&doc())).unwrap();
    near("holes", volume(made.body.body()), PLATE - 180.0 * PI);
    let c = [[0.0, 0.0], [8.0, 0.0], [0.0, 5.0]].map(|[x, y]| Point2::new(x, y));
    let sides = (0..3).map(|i| scx_planar::Segment::line(c[i], c[(i + 1) % 3]));
    let profile = scx_planar::Region::new(sides.collect(), Vec::new(), doc().resolution()).unwrap();
    let p = Pattern {
        seed: Seed::Pocket(scx_prismatic::Pocket {
            profile: &profile,
            plane: down(30.0),
            depth: 3.0,
        }),
        layout: mirror,
    };
    match pattern(&plate(), &p, &mut PlainCx::new().cx(&doc())) {
        Err(FeatureError::Op { cause, .. }) => assert_eq!(cause, PatternCause::MirroredSketch),
        other => panic!("{:?}", other.map(|d| volume(d.body.body()))),
    }
}

/// A level face split in two is still one floor, or one top beside the pocket. Where the split runs
/// through the pocket's mouth no one face goes round it, and that is said.
#[test]
fn level_faces_split_in_two() {
    let split = |b: &Brep, face: FaceId, y: f64| {
        let f = Frame::new(
            p3([0.0, y, 0.0]),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let plane = scx_surface::Surface::Plane(scx_surface::Plane::new(f));
        let tool = [scx_boolean::Tool::Surface(&plane)];
        scx_boolean::split_faces(b, &[face], &tool, &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    };
    let b = pocketed();
    let (floor, top) = ([40.0, 0.0, 6.0], [0.0, 0.0, 10.0]);
    let halves = split(&b, at(&b, floor), 3.0);
    repeats("half a floor", &halves, &[floor], ROUND, 5, 140_800.0);
    let both = [floor, [40.0, 5.0, 6.0]];
    repeats("both halves", &halves, &both, ROUND, 4, 140_800.0);
    let beside = split(&b, at(&b, top), 40.0);
    repeats("top beside", &beside, &[floor], ROUND, 4, 140_800.0);
    let through = split(&b, at(&b, top), 3.0);
    assert_eq!(open(&through, &[floor]), WhyOpen::RunsOut);
}

/// Whether a copy is sealed in, or stands apart, is asked of that copy: a cavity or a loose piece
/// that was there and goes in the same step does not hide it.
#[test]
fn a_copy_sealed_in_is_not_hidden_by_a_cavity_another_opens() {
    // the pad covers the third pocket; the second opens the cavity 4 x 6 x 4, of which 3 deep are
    // below its floor
    let padded = join(
        &pocketed(),
        &block([-58.0, -30.0, 10.0], [-20.0, 30.0, 16.0]),
    );
    let pad = 38.0 * 60.0 * 6.0;
    let hollow = cut(&padded, &block([-2.0, -3.0, 3.0], [2.0, 3.0, 7.0]));
    let floor = [[40.0, 0.0, 6.0]];
    let to = |count| row([-40.0, 0.0, 0.0], count);
    for (what, b, below) in [("whole", &padded, 0.0), ("hollow", &hollow, 72.0)] {
        assert!(
            matches!(why(b, &floor, to(3)), PatternCause::Buried),
            "{what}"
        );
        repeats(what, b, &floor, to(2), 4, PLATE + pad - 1600.0 - below);
    }
    // a pocket copied into the cavity itself opens into it
    let deep = cut(&padded, &block([-42.0, -3.0, 8.0], [-38.0, 3.0, 13.0]));
    let one = row([-80.0, 0.0, 0.0], 2);
    let want = PLATE + pad - 1600.0 - 72.0;
    repeats("into a cavity", &deep, &floor, one, 4, want);
}

#[test]
fn a_boss_apart_is_not_hidden_by_a_piece_another_joins() {
    // a loose block 2 beside the plate, which the second boss (reaching over the edge) bridges to
    let b = join(&plate(), &block([20.0, -5.0, 10.0], [40.0, 5.0, 14.0]));
    let b = join(&b, &block([62.0, -5.0, 0.0], [80.0, 5.0, 12.0]));
    let top = [[30.0, 0.0, 14.0]];
    // boss 2 at x 55 to 75: 800 less the 13 x 10 x 2 it shares with the block
    let want = PLATE + 800.0 + 18.0 * 120.0 + 800.0 - 260.0;
    let step = [35.0, 0.0, 0.0];
    repeats("two", &b, &top, row(step, 2), 4, want);
    // the third stands clear of everything
    assert!(matches!(why(&b, &top, row(step, 3)), PatternCause::Apart));
}

/// A pocket of 240 walls round (40, 0), 5 across its corners, 4 deep.
fn many_walls() -> Brep {
    let n = 240;
    let ring = |z: f64| {
        (0..n).map(move |i| {
            let (s, c) = scx_num::fmath::sin_cos(2.0 * PI * f64::from(i) / f64::from(n));
            p3([40.0 + 5.0 * c, 5.0 * s, z])
        })
    };
    let corners: Vec<Point3> = ring(6.0).chain(ring(14.0)).collect();
    let n = n as usize;
    let mut faces: Vec<Vec<usize>> = vec![(0..n).rev().collect(), (n..2 * n).collect()];
    faces.extend((0..n).map(|i| vec![i, (i + 1) % n, n + (i + 1) % n, n + i]));
    let tool = scx_make::polyhedron(&corners, &faces, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    cut(&plate(), &tool)
}

/// The walk that finds the pocket is paid for and stopped like the rest: a set stop answers before
/// a face is read, a grant too short for the outline ends in it, with no answer about the picks.
#[test]
fn the_walk_is_paid_for_and_stops() {
    use scx_num::error::ErrorKind;
    let kind = |b: &Brep, pick: [f64; 3], limit: u64, stop: &Stop| {
        let mut plain = PlainCx::with_budget(limit);
        let d = doc();
        let e = closing_faces(b, &[at(b, pick)], &mut plain.cx_stopping(&d, stop)).unwrap_err();
        assert!(matches!(e, ClosingError::Local(_)), "{e:?}");
        (e.kind(), plain.charged())
    };
    let set = Stop::new();
    set.set();
    let big = join(&plate(), &block([-50.0, -50.0, 10.0], [50.0, 50.0, 14.0]));
    let round = many_walls();
    for (b, pick) in [(&big, [0.0, 0.0, 14.0]), (&round, [40.0, 0.0, 6.0])] {
        assert_eq!(kind(b, pick, u64::MAX, &set), (ErrorKind::Cancelled, 0));
    }
    let (short, spent) = kind(&round, [40.0, 0.0, 6.0], 200, &Stop::new());
    assert_eq!(short, ErrorKind::Exhausted);
    assert!((200..1000).contains(&spent), "{spent}");
    // a wall: its own deletion is refused, and the walks and the second deletion draw on what is left
    let mut plain = PlainCx::new();
    let d = doc();
    let wall = [at(&pocketed(), [35.0, 0.0, 8.0])];
    let whole = closing_faces(&pocketed(), &wall, &mut plain.cx(&d)).unwrap();
    let all = plain.charged();
    assert_eq!(whole.healed.report.work, all);
    for limit in [all - 1, all / 2, 1] {
        let made = closing_faces(&pocketed(), &wall, &mut PlainCx::with_budget(limit).cx(&d));
        let e = made.map(|c| c.added).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {all}: {e:?}");
    }
    assert!(closing_faces(&pocketed(), &wall, &mut PlainCx::with_budget(all).cx(&d)).is_ok());
}

/// Its floor and one wall of the finely divided pocket give the whole of it.
#[test]
fn a_finely_divided_pocket_is_repeated_whole() {
    let b = many_walls();
    // 240 triangles of 12.5 sin(1.5 deg)
    let one = 4.0 * 240.0 * 12.5 * scx_num::fmath::sin(PI / 120.0);
    repeats(
        "floor",
        &b,
        &[[40.0, 0.0, 6.0]],
        ROUND,
        240,
        PLATE - 4.0 * one,
    );
}
