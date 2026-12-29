// Written for solidcorex. Apache-2.0.
//! `FE6b`: patterns of a cut or a boss, made as one n-ary Boolean, judged against closed
//! forms (n times an instance's volume, a lens for two overlapping holes, half a hole at an
//! edge) and against the layout's own geometry (points and tangents of lines and arcs). Every
//! result passes the contract, is the same twice and leaves its input unchanged.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_prismatic::{
    Depth, FeatureError, Featured, Hole, Layout, Leg, LegFault, MOST_INSTANCES, Op, Orient,
    Pattern, PatternCause, Pocket, Seed, Shape, Skip, Spacing, Stage, hole, pattern,
};
use scx_testkit::bodies::made::block;

type Out = Result<Featured<Skip>, FeatureError<PatternCause>>;

fn doc() -> Document {
    Document::default()
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn cube(at: [f64; 3], size: [f64; 3]) -> Brep {
    block(
        &frame(at, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        size.map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body
}

/// The block 40 x 30 x 20 with its low corner at the origin: top face at z = 20.
fn slab() -> Brep {
    cube([0.0; 3], [40.0, 30.0, 20.0])
}

const SLAB: f64 = 40.0 * 30.0 * 20.0;

fn down(x: f64, y: f64) -> Frame {
    frame([x, y, 20.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0])
}

fn through(x: f64, y: f64, d: f64) -> Seed<'static> {
    Seed::Hole(Hole {
        at: down(x, y),
        shape: Shape::Simple { diameter: d },
        depth: Depth::Through,
    })
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    m.volume
}

fn near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn twice(body: &Brep, p: &Pattern<'_>) -> Out {
    let before = body.clone();
    let a = run(|cx| pattern(body, p, cx));
    let b = run(|cx| pattern(body, p, cx));
    assert!(body.same_content(&before), "input unchanged");
    match (&a, &b) {
        (Ok(a), Ok(b)) => {
            assert!(a.body.body().same_content(b.body.body()), "same twice");
            assert_eq!(a.changes, b.changes);
            assert_eq!(a.report, b.report);
        }
        (Err(a), Err(b)) => assert_eq!(a.to_string(), b.to_string()),
        _ => panic!("one run failed and the other did not"),
    }
    a
}

fn made(body: &Brep, p: &Pattern<'_>) -> Featured<Skip> {
    twice(body, p).unwrap()
}

fn refused(body: &Brep, p: &Pattern<'_>, stage: Stage) -> PatternCause {
    match twice(body, p) {
        Err(FeatureError::Op { step, cause }) => {
            assert_eq!(step.stage, stage, "{cause:?}");
            cause
        }
        other => panic!("expected a refusal, got {other:?}"),
    }
}

fn rect(w: f64, h: f64) -> Region {
    let p = Point2::new;
    let (a, b) = (0.5 * w, 0.5 * h);
    let c = [p(-a, -b), p(a, -b), p(a, b), p(-a, b)];
    Region::new(
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect(),
        Vec::new(),
        doc().resolution(),
    )
    .unwrap()
}

#[test]
fn a_row_of_holes_removes_n_cylinders_and_n_times_the_faces() {
    let r = 2.0;
    let one = run(|cx| {
        hole(
            &slab(),
            &Hole {
                at: down(8.0, 15.0),
                shape: Shape::Simple { diameter: 2.0 * r },
                depth: Depth::Through,
            },
            cx,
        )
    })
    .unwrap();
    let per = one.body.body().faces().count() - 6;
    let p = Pattern {
        seed: through(8.0, 15.0, 2.0 * r),
        layout: Layout::Linear {
            step: Vec3::new(8.0, 0.0, 0.0),
            count: 4,
        },
    };
    let got = made(&slab(), &p);
    near(
        volume(got.body.body()),
        SLAB - 4.0 * PI * r * r * 20.0,
        "4 holes",
    );
    assert_eq!(got.body.body().faces().count(), 6 + 4 * per);
    assert!(got.report.skipped.is_empty());
}

#[test]
fn a_grid_of_pockets_removes_each_pocket() {
    let profile = rect(4.0, 3.0);
    let p = Pattern {
        seed: Seed::Pocket(Pocket {
            profile: &profile,
            plane: down(6.0, 6.0),
            depth: 5.0,
        }),
        layout: Layout::Grid {
            steps: [Vec3::new(9.0, 0.0, 0.0), Vec3::new(0.0, 8.0, 0.0)],
            counts: [4, 3],
        },
    };
    let got = made(&slab(), &p);
    near(
        volume(got.body.body()),
        SLAB - 12.0 * 4.0 * 3.0 * 5.0,
        "3 x 4 pockets",
    );
}

#[test]
fn a_circle_of_holes_fills_the_turn() {
    let r = 1.5;
    let p = Pattern {
        seed: through(28.0, 15.0, 2.0 * r),
        layout: Layout::Circular {
            origin: Point3::new(20.0, 15.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            count: 6,
            spacing: Spacing::Fill,
        },
    };
    let got = made(&slab(), &p);
    near(
        volume(got.body.body()),
        SLAB - 6.0 * PI * r * r * 20.0,
        "6 holes",
    );
}

#[test]
fn overlapping_holes_remove_their_union() {
    // Two through holes of radius 2 with centres 3 apart: the union of two discs is two
    // discs less their lens, 2 r^2 acos(d / 2r) - (d / 2) sqrt(4 r^2 - d^2).
    let (r, d) = (2.0_f64, 3.0_f64);
    let p = Pattern {
        seed: through(15.0, 15.0, 2.0 * r),
        layout: Layout::Linear {
            step: Vec3::new(d, 0.0, 0.0),
            count: 2,
        },
    };
    let got = made(&slab(), &p);
    let lens = 2.0 * r * r * fmath::acos(d / (2.0 * r)) - 0.5 * d * (4.0 * r * r - d * d).sqrt();
    near(
        volume(got.body.body()),
        SLAB - (2.0 * PI * r * r - lens) * 20.0,
        "two overlapping holes",
    );
}

#[test]
fn instances_off_the_body_are_skipped_and_named() {
    // Holes at x = 8, 16, 24, 32, 40, 48 of radius 2 in a 40-long slab: the one at 40 is cut
    // in half by the end face, the one at 48 is clear.
    let r = 2.0;
    let p = Pattern {
        seed: through(8.0, 15.0, 2.0 * r),
        layout: Layout::Linear {
            step: Vec3::new(8.0, 0.0, 0.0),
            count: 6,
        },
    };
    let got = made(&slab(), &p);
    near(
        volume(got.body.body()),
        SLAB - 4.5 * PI * r * r * 20.0,
        "four and a half holes",
    );
    let skipped: Vec<_> = got
        .report
        .skipped
        .iter()
        .map(|s| (s.item, s.cause))
        .collect();
    assert_eq!(skipped, [(5, Skip::Clear)]);
}

#[test]
fn a_pattern_that_misses_everywhere_is_refused() {
    let p = Pattern {
        seed: through(100.0, 15.0, 4.0),
        layout: Layout::Linear {
            step: Vec3::new(8.0, 0.0, 0.0),
            count: 3,
        },
    };
    assert_eq!(refused(&slab(), &p, Stage::Boolean), PatternCause::Misses);
}

#[test]
fn a_layout_that_repeats_itself_is_refused() {
    let p = Pattern {
        seed: through(28.0, 15.0, 2.0),
        layout: Layout::Circular {
            origin: Point3::new(20.0, 15.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            count: 4,
            spacing: Spacing::Step(TAU / 3.0),
        },
    };
    assert_eq!(
        refused(&slab(), &p, Stage::Params),
        PatternCause::Coincident {
            first: 0,
            second: 3
        }
    );
}

#[test]
fn a_row_of_bosses_adds_n_blocks_and_a_clear_one_stands_alone() {
    let boss = cube([2.0, 2.0, 20.0], [4.0, 4.0, 3.0]);
    let p = Pattern {
        seed: Seed::Tool {
            body: &boss,
            op: Op::Join,
        },
        layout: Layout::Linear {
            step: Vec3::new(10.0, 0.0, 0.0),
            count: 4,
        },
    };
    let got = made(&slab(), &p);
    near(volume(got.body.body()), SLAB + 4.0 * 48.0, "4 bosses");
    assert_eq!(
        got.body.body().regions().count(),
        2,
        "one solid and the outside"
    );
    // Five: the fifth lies at x = 42..46, off the slab, and is its own solid (set rule).
    let p = Pattern {
        layout: Layout::Linear {
            step: Vec3::new(10.0, 0.0, 0.0),
            count: 5,
        },
        ..p
    };
    let got = made(&slab(), &p);
    near(volume(got.body.body()), SLAB + 5.0 * 48.0, "5 bosses");
    assert!(got.report.skipped.is_empty());
    assert_eq!(
        got.body.body().regions().count(),
        3,
        "two solids and the outside"
    );
}

#[test]
fn a_tool_body_is_copied_round_the_axis() {
    let slot = cube([9.0, 14.0, -1.0], [2.0, 2.0, 22.0]);
    let p = Pattern {
        seed: Seed::Tool {
            body: &slot,
            op: Op::Cut,
        },
        layout: Layout::Circular {
            origin: Point3::new(20.0, 15.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            count: 4,
            spacing: Spacing::Fill,
        },
    };
    let got = made(&slab(), &p);
    // Four 2 x 2 slots through the slab's 20, a quarter turn apart about its centre.
    near(volume(got.body.body()), SLAB - 4.0 * 4.0 * 20.0, "4 slots");
}

fn path_legs() -> [Leg; 2] {
    [
        Leg::Line {
            to: Point3::new(10.0, 0.0, 0.0),
        },
        Leg::Arc {
            centre: Point3::new(10.0, 10.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            angle: FRAC_PI_2,
        },
    ]
}

fn close(a: Vec3, b: Vec3, what: &str) {
    assert!(
        (a - b).length() <= 1e-12 * 30.0,
        "{what}: {a:?} against {b:?}"
    );
}

#[test]
fn a_path_of_a_line_and_an_arc_places_and_turns_by_arc_length() {
    let legs = path_legs();
    let zone = doc().resolution().zone().mm();
    let total = 10.0 + 10.0 * FRAC_PI_2;
    for orient in [Orient::Fixed, Orient::Follow] {
        let maps = Layout::Path {
            start: Point3::ORIGIN,
            legs: &legs,
            count: 3,
            spacing: Spacing::Fill,
            orient,
        }
        .maps(zone)
        .unwrap();
        assert_eq!(maps.len(), 3);
        // Halfway: on the arc, u = total / 2 - 10 along it, at angle phi = u / 10.
        let phi = (0.5 * total - 10.0) / 10.0;
        let want = [
            (Vec3::new(0.0, 0.0, 0.0), 0.0),
            (
                Vec3::new(
                    10.0 + 10.0 * fmath::sin(phi),
                    10.0 - 10.0 * fmath::cos(phi),
                    0.0,
                ),
                phi,
            ),
            (Vec3::new(20.0, 10.0, 0.0), FRAC_PI_2),
        ];
        for (m, (p, angle)) in maps.iter().zip(want) {
            close(m.apply(Point3::ORIGIN) - Point3::ORIGIN, p, "point");
            let t = m.apply_vec(Vec3::new(1.0, 0.0, 0.0));
            let want_t = match orient {
                Orient::Fixed => Vec3::new(1.0, 0.0, 0.0),
                Orient::Follow => Vec3::new(fmath::cos(angle), fmath::sin(angle), 0.0),
            };
            close(t, want_t, "tangent");
            assert!(m.is_rigid(1e-12));
        }
    }
}

#[test]
fn a_corner_turns_the_frame_by_the_least_turn() {
    let legs = [
        Leg::Line {
            to: Point3::new(10.0, 0.0, 0.0),
        },
        Leg::Line {
            to: Point3::new(10.0, 10.0, 0.0),
        },
    ];
    let maps = Layout::Path {
        start: Point3::ORIGIN,
        legs: &legs,
        count: 3,
        spacing: Spacing::Step(10.0),
        orient: Orient::Follow,
    }
    .maps(doc().resolution().zone().mm())
    .unwrap();
    // The corner instance takes the leg after it.
    close(
        maps[1].apply_vec(Vec3::new(1.0, 0.0, 0.0)),
        Vec3::new(0.0, 1.0, 0.0),
        "corner",
    );
    close(
        maps[2].apply(Point3::ORIGIN) - Point3::ORIGIN,
        Vec3::new(10.0, 10.0, 0.0),
        "end",
    );
}

#[test]
fn holes_along_a_path_cut_n_cylinders() {
    // The path of a line and a quarter arc laid on the slab's top, holes of radius 1.5.
    let legs = [
        Leg::Line {
            to: Point3::new(18.0, 6.0, 20.0),
        },
        Leg::Arc {
            centre: Point3::new(18.0, 16.0, 20.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            angle: FRAC_PI_2,
        },
    ];
    let r = 1.5;
    let p = Pattern {
        seed: through(6.0, 6.0, 2.0 * r),
        layout: Layout::Path {
            start: Point3::new(6.0, 6.0, 20.0),
            legs: &legs,
            count: 4,
            spacing: Spacing::Fill,
            orient: Orient::Follow,
        },
    };
    let got = made(&slab(), &p);
    near(
        volume(got.body.body()),
        SLAB - 4.0 * PI * r * r * 20.0,
        "4 holes on a path",
    );
}

/// A count no pattern has is refused before its maps are made, whatever the layout: four thousand
/// million of them would take hundreds of gigabytes, and an allocation that fails ends the process.
/// The largest count is laid out.
#[test]
fn a_layout_has_a_largest_count() {
    let zone = doc().resolution().zone().mm();
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let y = Vec3::new(0.0, 1.0, 0.0);
    let legs = [Leg::Line {
        to: Point3::new(10.0, 0.0, 0.0),
    }];
    let layouts = |count: u32| {
        [Spacing::Fill, Spacing::Step(1e-9)].map(|spacing| {
            [
                Layout::Linear { step: x, count },
                Layout::Grid {
                    steps: [x, y],
                    counts: [count, 1],
                },
                Layout::Grid {
                    steps: [x, y],
                    counts: [1, count],
                },
                Layout::Circular {
                    origin: Point3::ORIGIN,
                    axis: z,
                    count,
                    spacing,
                },
                Layout::Path {
                    start: Point3::ORIGIN,
                    legs: &legs,
                    count,
                    spacing,
                    orient: Orient::Follow,
                },
            ]
        })
    };
    let most = MOST_INSTANCES;
    for count in [u32::MAX, 1 << 31, most + 1] {
        for l in layouts(count).iter().flatten() {
            let e = l.maps(zone).unwrap_err();
            let asked = u64::from(count);
            assert_eq!(e, PatternCause::TooMany { count: asked }, "{l:?}");
        }
    }
    let grid = |n, m| Layout::Grid {
        steps: [x, y],
        counts: [n, m],
    };
    for (n, m) in [(65_535, 65_537), (1 << 16, 1 << 16), (1025, 1024)] {
        let count = u64::from(n) * u64::from(m);
        let e = grid(n, m).maps(zone).unwrap_err();
        assert_eq!(e, PatternCause::TooMany { count });
    }
    // none along one direction is a count of zero, however many there are along the other
    for (n, m) in [(0, u32::MAX), (u32::MAX, 0)] {
        assert_eq!(grid(n, m).maps(zone).unwrap_err(), PatternCause::Count);
    }
    for l in [
        Layout::Linear {
            step: x,
            count: most,
        },
        grid(1024, 1024),
    ] {
        assert_eq!(l.maps(zone).unwrap().len(), most as usize, "{l:?}");
    }
}

#[test]
fn bad_layouts_are_refused_with_their_cause() {
    let zone = doc().resolution().zone().mm();
    let linear = |step, count| Layout::Linear { step, count }.maps(zone).unwrap_err();
    assert_eq!(linear(Vec3::new(1.0, 0.0, 0.0), 0), PatternCause::Count);
    assert_eq!(linear(Vec3::new(0.0, 0.0, 0.0), 3), PatternCause::Step);
    assert_eq!(linear(Vec3::new(f64::NAN, 0.0, 0.0), 3), PatternCause::Step);
    let grid = Layout::Grid {
        steps: [Vec3::new(1.0, 0.0, 0.0); 2],
        counts: [u32::MAX, 2],
    };
    let count = 2 * u64::from(u32::MAX);
    assert_eq!(
        grid.maps(zone).unwrap_err(),
        PatternCause::TooMany { count }
    );
    let circ = |axis, spacing| {
        Layout::Circular {
            origin: Point3::ORIGIN,
            axis,
            count: 3,
            spacing,
        }
        .maps(zone)
        .unwrap_err()
    };
    assert_eq!(
        circ(Vec3::new(0.0, 0.0, 0.0), Spacing::Fill),
        PatternCause::Axis
    );
    let z = Vec3::new(0.0, 0.0, 1.0);
    assert_eq!(circ(z, Spacing::Step(0.0)), PatternCause::Spacing);
    assert_eq!(circ(z, Spacing::Step(f64::INFINITY)), PatternCause::Spacing);
    let path = |legs: &[Leg], spacing, orient| {
        Layout::Path {
            start: Point3::ORIGIN,
            legs,
            count: 3,
            spacing,
            orient,
        }
        .maps(zone)
        .unwrap_err()
    };
    let f = Orient::Fixed;
    assert_eq!(path(&[], Spacing::Fill, f), PatternCause::PastEnd);
    let leg = |leg, fault| PatternCause::Leg { leg, fault };
    let line = |x: f64, y: f64| Leg::Line {
        to: Point3::new(x, y, 0.0),
    };
    assert_eq!(
        path(&[line(0.0, 0.0)], Spacing::Fill, f),
        leg(0, LegFault::Short)
    );
    let arc = |centre: [f64; 3], axis: [f64; 3], angle| Leg::Arc {
        centre: Point3::new(centre[0], centre[1], centre[2]),
        axis: Vec3::new(axis[0], axis[1], axis[2]),
        angle,
    };
    let l = line(10.0, 0.0);
    assert_eq!(
        path(&[l, arc([10.0, 5.0, 0.0], [0.0; 3], 1.0)], Spacing::Fill, f),
        leg(1, LegFault::Axis)
    );
    for a in [0.0, f64::NAN, 7.0] {
        assert_eq!(
            path(
                &[l, arc([10.0, 5.0, 0.0], [0.0, 0.0, 1.0], a)],
                Spacing::Fill,
                f
            ),
            leg(1, LegFault::Angle)
        );
    }
    assert_eq!(
        path(
            &[l, arc([10.0, 5.0, 3.0], [0.0, 0.0, 1.0], 1.0)],
            Spacing::Fill,
            f
        ),
        leg(1, LegFault::OffPlane)
    );
    assert_eq!(
        path(&[l, line(0.0, 0.0)], Spacing::Fill, Orient::Follow),
        leg(1, LegFault::Reverses)
    );
    // Going back the way it came is a path for moved-only instances.
    assert!(
        Layout::Path {
            start: Point3::ORIGIN,
            legs: &[l, line(5.0, 0.0)],
            count: 3,
            spacing: Spacing::Fill,
            orient: f,
        }
        .maps(zone)
        .is_ok()
    );
    assert_eq!(path(&[l], Spacing::Step(6.0), f), PatternCause::PastEnd);
    assert_eq!(path(&[l], Spacing::Step(-1.0), f), PatternCause::Spacing);
}

#[test]
fn causes_have_kinds_and_names() {
    use scx_prismatic::Caused;
    assert_eq!(PatternCause::Misses.kind(), ErrorKind::Refused);
    // asking for none is a mistake in the input, asking for too many runs into a limit
    let many = PatternCause::TooMany { count: 1 << 21 };
    assert_eq!(
        (PatternCause::Count.kind(), PatternCause::Count.name()),
        (ErrorKind::Refused, "count")
    );
    assert_eq!(
        (many.kind(), many.name()),
        (ErrorKind::Exhausted, "too_many")
    );
    // and the pattern itself says the same as its layout
    let p = Pattern {
        seed: through(10.0, 10.0, 4.0),
        layout: Layout::Linear {
            step: Vec3::new(1.0, 0.0, 0.0),
            count: 1 << 21,
        },
    };
    let e = twice(&slab(), &p).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Exhausted);
    assert_eq!(refused(&slab(), &p, Stage::Params), many);
    assert_eq!(PatternCause::Misses.name(), "misses");
    assert_eq!(
        PatternCause::Leg {
            leg: 2,
            fault: LegFault::OffPlane
        }
        .name(),
        "leg_off_plane"
    );
    assert_eq!(
        PatternCause::Coincident {
            first: 0,
            second: 1
        }
        .name(),
        "coincident"
    );
}

#[test]
fn a_pattern_of_one_is_the_feature_itself() {
    let seed = Hole {
        at: down(20.0, 15.0),
        shape: Shape::Simple { diameter: 4.0 },
        depth: Depth::Through,
    };
    let one = run(|cx| hole(&slab(), &seed, cx)).unwrap();
    let p = Pattern {
        seed: Seed::Hole(seed),
        layout: Layout::Linear {
            step: Vec3::new(1.0, 0.0, 0.0),
            count: 1,
        },
    };
    let got = made(&slab(), &p);
    assert!(got.body.body().same_content(one.body.body()));
    assert_eq!(got.changes, one.changes);
}
