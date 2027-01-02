// Written for solidcorex. Apache-2.0.
//! A straight sweep that changes size: each point of the profile runs straight to one place, so the
//! wall of a straight side is a plane (issue 4503). The volumes are the closed form of a section
//! that grows evenly from 1 to `k` along `L`: its area times `L (1 + k + k^2) / 3`, wherever the
//! path runs through it.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceSide};
use scx_curve::Curve;
use scx_make::{
    Made, Orientation, Path, PathFrame, Piece, Shape, SweepFaces, Wall, sweep, sweep_open,
};
use scx_mass::{Mass, MassSpec, RelAccuracy, area, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Region, Segment};
use scx_record::{Limits, read_text};
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

const LENGTH: f64 = 50.0;

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn lines(corners: &[Point2]) -> Vec<Segment> {
    (0..corners.len())
        .map(|i| Segment::line(corners[i], corners[(i + 1) % corners.len()]))
        .collect()
}

/// The square of side `2 h` about `(x, y)`, clockwise for a hole.
fn square((x, y): (f64, f64), h: f64, hole: bool) -> Vec<Segment> {
    let mut c = [
        q(x - h, y - h),
        q(x + h, y - h),
        q(x + h, y + h),
        q(x - h, y + h),
    ];
    if hole {
        c.reverse();
    }
    lines(&c)
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, Document::default().resolution()).unwrap()
}

/// `profile` along `LENGTH` up from the origin, by `shape`, with `settings`.
fn swept(profile: &Region, shape: Shape, settings: Settings) -> Made<SweepFaces> {
    let doc = Document::default();
    let at = |z: f64| Point3::new(0.0, 0.0, z);
    let way = [Piece::Line {
        from: at(0.0),
        to: at(LENGTH),
    }];
    let path = Path::new(&way, doc.resolution()).unwrap();
    let plane = Frame::new(at(0.0), Vec3::Z, Vec3::X).unwrap();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = sweep(profile, &plane, &path, &PathFrame::Shaped(shape), &mut cx).unwrap();
    let bad = violations(&made.body.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
    for f in made.body.faces() {
        assert!(
            !f.shell(FaceSide::Front).region().is_solid(),
            "a face's front is outside"
        );
        assert!(
            f.shell(FaceSide::Back).region().is_solid(),
            "a face's back is the solid"
        );
    }
    made
}

fn ending(end_scale: f64) -> Shape {
    Shape {
        end_scale,
        ..Shape::PLAIN
    }
}

fn measured(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-11).unwrap()).with_about(Point3::ORIGIN);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    mass(b, &spec, &mut scratch, &mut Budget::unlimited(), &stop).unwrap()
}

fn near(got: f64, want: f64, reach: f64, what: &str) {
    assert!(
        (got - want).abs() <= reach * want.abs(),
        "{what}: {got} against {want}"
    );
}

/// How many of `b`'s faces are planes, and how many of its edges are lines.
fn flat(b: &Brep) -> (usize, usize) {
    (
        b.faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .count(),
        b.edges()
            .filter(|e| {
                matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                )
            })
            .count(),
    )
}

fn volume(area: f64, k: f64) -> f64 {
    area * LENGTH * (1.0 + k + k * k) / 3.0
}

/// The square of 10 at an end scale of 0.5, 1 and 2: six planes and twelve lines, whether the
/// geometry is proved or sampled. Each of the four walls is a trapezium of the mean width `5 (1 +
/// k)` and the slant height `hypot(50, 5 (1 - k))`.
#[test]
fn a_square_that_changes_size_has_six_planes() {
    for k in [0.5_f64, 1.0, 2.0] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let made = swept(
                &region(square((0.0, 0.0), 5.0, false), vec![]),
                ending(k),
                Settings::new().with_proofs(proofs),
            );
            let b = &made.body;
            assert_eq!(flat(b), (6, 12), "{k} {proofs:?}");
            assert_eq!(
                (b.faces().len(), b.edges().len()),
                (6, 12),
                "{k} {proofs:?}"
            );
            let m = measured(b);
            near(m.volume, volume(100.0, k), 1e-12, "volume");
            let walls = 4.0 * 5.0 * (1.0 + k) * LENGTH.hypot(5.0 * (1.0 - k));
            near(m.area, walls + 100.0 * (1.0 + k * k), 1e-12, "area");
        }
    }
}

/// The profile's walls alone, as a sheet: three sides of the square of 10 in a row, and all four
/// closed into a tube without ends. Each wall is the square's own.
#[test]
fn an_open_profile_that_changes_size_has_flat_walls() {
    let doc = Document::default();
    let sides = square((0.0, 0.0), 5.0, false);
    let way = [Piece::Line {
        from: Point3::ORIGIN,
        to: Point3::new(0.0, 0.0, LENGTH),
    }];
    let path = Path::new(&way, doc.resolution()).unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    for (n, edges) in [(3_usize, 10), (4, 12)] {
        let chain = Polycurve::new(sides[..n].to_vec(), doc.resolution()).unwrap();
        for k in [0.5_f64, 1.0, 2.0] {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let frame = PathFrame::Shaped(ending(k));
            let made = sweep_open(&chain, &plane, &path, &frame, &mut cx).unwrap();
            let found = scx_check::check(&made.body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(found.is_clean(), "{n} {k}: {found:?}");
            assert_eq!(found.class, scx_check::Class::Sheet, "{n} {k}");
            assert_eq!(flat(&made.body), (n, edges), "{n} {k}");
            let accuracy = RelAccuracy::new(1e-11).unwrap();
            let budget = &mut Budget::unlimited();
            let got = area(&made.body, accuracy, &mut Scratch::new(), budget, &stop).unwrap();
            let wall = 5.0 * (1.0 + k) * LENGTH.hypot(5.0 * (1.0 - k));
            near(got.value, n as f64 * wall, 1e-12, "area");
        }
    }
}

/// With a hole, and with the path beside the middle of the profile or outside it, each wall is
/// still flat.
#[test]
fn holes_and_a_path_beside_the_middle_keep_flat_walls() {
    let holed = region(
        square((0.0, 0.0), 5.0, false),
        vec![square((1.0, 0.5), 2.0, true)],
    );
    let aside = region(square((3.0, -2.0), 5.0, false), vec![]);
    let outside = region(square((20.0, 0.0), 5.0, false), vec![]);
    for (what, profile, area, faces) in [
        ("a hole", holed, 84.0, 10),
        ("aside", aside, 100.0, 6),
        ("outside", outside, 100.0, 6),
    ] {
        for k in [0.5, 2.0] {
            let made = swept(&profile, ending(k), Settings::new());
            assert_eq!(flat(&made.body).0, faces, "{what} {k}");
            assert_eq!(made.body.faces().len(), faces, "{what} {k}");
            near(measured(&made.body).volume, volume(area, k), 1e-12, what);
        }
    }
}

/// The faces are told by segment as they were: wall `i` holds both ends of segment `i`.
#[test]
fn each_flat_wall_is_told_by_its_own_side() {
    let corners = [q(-5.0, -5.0), q(5.0, -5.0), q(5.0, 5.0), q(-5.0, 5.0)];
    let made = swept(
        &region(lines(&corners), vec![]),
        ending(0.5),
        Settings::new(),
    );
    for (i, wall) in made.faces.walls[0][0].iter().enumerate() {
        let Wall::Face(id) = *wall else {
            panic!("{wall:?}")
        };
        let on: Vec<Point3> = made
            .body
            .face(id)
            .unwrap()
            .loops()
            .flat_map(|l| {
                l.uses()
                    .map(|u| u.edge().start().point())
                    .collect::<Vec<_>>()
            })
            .collect();
        for c in [corners[i], corners[(i + 1) % 4]] {
            let at = Point3::new(c.x, c.y, 0.0);
            assert!(
                on.iter().any(|p| p.distance(at) < 1e-12),
                "wall {i}: {on:?}"
            );
        }
    }
}

/// A side that is a cubic: straight, it is as good as a line, whatever its speed (a region reads an
/// exactly straight one as a line itself); bent by more than the rounding of its points it is no
/// plane, and the walls beside it still are. With geometry promotion off, one that is straight
/// but for its rounding stays the curve it was given as.
///
/// The bend adds to the section the integral of `3 t (1 - t) bow` along x. With x's Bezier points
/// -5, -4, 1 and 5, `x' = 3 ((1 - t)^2 + 10 t (1 - t) + 4 t^2)`, so that is
/// `9 bow (1/20 + 10/30 + 4/20) = 5.25 bow`.
#[test]
fn a_straight_side_given_as_a_curve_is_flat_too() {
    let with = |bow: f64| {
        let mut sides = square((0.0, 0.0), 5.0, false);
        sides[0] = Segment::Cubic {
            start: q(-5.0, -5.0),
            c1: q(-4.0, -5.0 - bow),
            c2: q(1.0, -5.0 - bow),
            end: q(5.0, -5.0),
        };
        region(sides, vec![])
    };
    let planes = |bow: f64, k: f64, settings: Settings| {
        let made = swept(&with(bow), ending(k), settings);
        near(
            measured(&made.body).volume,
            volume(100.0 + 5.25 * bow, k),
            1e-10,
            "volume",
        );
        assert_eq!(made.body.faces().len(), 6);
        flat(&made.body).0
    };
    let on = Settings::new();
    assert_eq!(planes(0.0, 0.5, on), 6);
    assert_eq!(planes(0.0, 2.0, on), 6);
    assert_eq!(planes(5e-10, 0.5, on), 6);
    assert_eq!(planes(1e-7, 0.5, on), 5);
    assert_eq!(planes(2e-5, 0.5, on), 5);
    assert_eq!(
        planes(5e-10, 0.5, on.with_geometry_promotion_disabled(true)),
        5
    );
}

/// Half a disc about the path has one flat wall and one on a cone; the same half disc beside the
/// path has a flat wall and a wall swept by its law. Both share straight edges.
#[test]
fn a_flat_wall_stands_beside_a_round_one() {
    for (x, kind) in [(0.0, "cone"), (12.0, "swept")] {
        let (a, b) = (q(x, -4.0), q(x, 4.0));
        let round = Segment::arc(q(x, 0.0), a, b, Sense::Forward);
        let profile = region(vec![round, Segment::line(b, a)], vec![]);
        for k in [0.5, 2.0] {
            let made = swept(&profile, ending(k), Settings::new());
            let (planes, straight) = flat(&made.body);
            assert_eq!((planes, straight), (3, 4), "{kind} {k}");
            let wall = made
                .body
                .faces()
                .find(|f| !matches!(f.surface(), Surface::Plane(_)))
                .unwrap();
            let got = match wall.surface() {
                Surface::Cone(_) => "cone",
                Surface::Procedural(_) => "swept",
                other => panic!("{other:?}"),
            };
            assert_eq!(got, kind, "{k}");
            near(measured(&made.body).volume, volume(8.0 * PI, k), 1e-7, kind);
        }
    }
}

/// The square of 10 halved along two lines, the second to `to`, by the orientation `orientation`.
fn along_two_lines(to: Point3, orientation: Orientation) -> Brep {
    let doc = Document::default();
    let knee = Point3::new(0.0, 0.0, LENGTH - 0.1);
    let way = [
        Piece::Line {
            from: Point3::ORIGIN,
            to: knee,
        },
        Piece::Line { from: knee, to },
    ];
    let path = Path::new(&way, doc.resolution()).unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let shape = Shape {
        orientation,
        ..ending(0.5)
    };
    let profile = region(square((0.0, 0.0), 5.0, false), vec![]);
    let made = sweep(&profile, &plane, &path, &PathFrame::Shaped(shape), &mut cx).unwrap();
    near(
        measured(&made.body).volume,
        volume(100.0, 0.5),
        1e-7,
        "volume",
    );
    made.body
}

/// A path given as two lines in a row is one line, so the walls are as flat.
#[test]
fn two_lines_in_a_row_keep_the_walls_flat() {
    let to = Point3::new(0.0, 0.0, LENGTH);
    let b = along_two_lines(to, Orientation::Perpendicular);
    assert_eq!(flat(&b), (6, 12));
    near(measured(&b).volume, volume(100.0, 0.5), 1e-12, "volume");
}

/// The second line ends 8e-10 mm beside the first one's, so it is turned by 8e-9. Square to the
/// path the profile's corners turn by 6e-8 mm with it. Held to a direction that is 0.01 from the
/// path the profile turns about the path by 8e-7, its corners by 6e-6 mm. No corner runs straight.
#[test]
fn a_second_line_that_turns_the_profile_keeps_swept_walls() {
    let to = Point3::new(0.0, 8e-10, LENGTH);
    let along = Vec3::new(0.01, 0.0, 1.0).normalized().unwrap();
    for orientation in [
        Orientation::Perpendicular,
        Orientation::Direction {
            along,
            least_sine: 1e-3,
        },
    ] {
        let b = along_two_lines(to, orientation);
        assert_eq!(flat(&b).0, 2, "{orientation:?}");
    }
}

/// The square narrowed to half its size as it was stored before its walls were planes (record
/// version 40, written at 5ee4dd327b): it opens with the four swept walls it was stored with, and
/// encloses what the one built today does.
#[test]
fn a_body_stored_with_swept_walls_opens_as_it_was() {
    let stored = read_text(
        include_str!("data/body_v40_narrowing_square.txt"),
        &Document::default(),
        Limits::default(),
    )
    .unwrap();
    assert_eq!(flat(&stored).0, 2);
    let swept_walls = stored
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
        .count();
    assert_eq!(swept_walls, 4);
    near(measured(&stored).volume, volume(100.0, 0.5), 1e-9, "volume");
}

/// A profile that turns as it narrows has no flat wall.
#[test]
fn a_twist_bends_the_walls() {
    let profile = region(square((0.0, 0.0), 5.0, false), vec![]);
    let twisted = Shape {
        twist: FRAC_PI_2,
        ..ending(0.5)
    };
    assert_eq!(flat(&swept(&profile, twisted, Settings::new()).body).0, 2);
}

/// A profile kept parallel along a slanted path is sized across the path only. The sides square to
/// the path stay parallel to themselves, and their walls are planes. A side that leans along the
/// path turns, and its wall is no plane. The sections still hold `k^2` of the area across the path,
/// so the volume is the same closed form with the height the path rises.
#[test]
fn a_slanted_path_keeps_the_walls_flat_whose_sides_are_square_to_it() {
    let profile = region(square((0.0, 0.0), 5.0, false), vec![]);
    let doc = Document::default();
    for ((x, y), planes) in [((20.0, 0.0), 4), ((20.0, 10.0), 2)] {
        let way = [Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(x, y, LENGTH),
        }];
        let path = Path::new(&way, doc.resolution()).unwrap();
        let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let frame = PathFrame::Shaped(Shape {
            orientation: Orientation::Parallel {
                least_crossing: 0.1,
            },
            ..ending(0.5)
        });
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = sweep(&profile, &plane, &path, &frame, &mut cx).unwrap();
        let bad = violations(&made.body.edit(), Tolerance::default());
        assert!(bad.is_empty(), "{bad:?}");
        assert_eq!(flat(&made.body), (planes, 12), "({x}, {y})");
        near(
            measured(&made.body).volume,
            volume(100.0, 0.5),
            1e-7,
            "slanted",
        );
    }
}
