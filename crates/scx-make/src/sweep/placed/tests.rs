// Written for solidcorex. Apache-2.0.
//! The search for where along a path a profile is drawn (row `PF11954`): its work and its stops.
#![allow(clippy::unwrap_used)]

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::{Stop as Stopping, Stopped};
use scx_num::units::Resolution;

use super::*;
use crate::{PathFrame, Shape};

/// A closed path that crosses the plane `y = 0` on each of its first `n` pieces, going to and fro,
/// and comes back below it.
fn zigzag(n: u32) -> Path {
    let mut at = vec![Point3::ORIGIN];
    for i in 1..=n {
        let y = if i % 2 == 1 { 10.0 } else { -10.0 };
        at.push(Point3::new(10.0 * f64::from(i), y, 0.0));
    }
    at.push(Point3::new(10.0 * f64::from(n), -30.0, 0.0));
    at.push(Point3::new(0.0, -30.0, 0.0));
    at.push(Point3::ORIGIN);
    let lines: Vec<Piece> = (at.iter().zip(at.iter().skip(1)))
        .map(|(&from, &to)| Piece::Line { from, to })
        .collect();
    Path::new(&lines, Resolution::DEFAULT).unwrap()
}

fn square() -> Polycurve {
    let at = [[-0.2, -0.2], [0.2, -0.2], [0.2, 0.2], [-0.2, 0.2]].map(|[x, y]| Point2::new(x, y));
    let sides = at.iter().zip(at.iter().cycle().skip(1));
    let sides = sides.map(|(a, b)| Segment::line(*a, *b)).collect();
    Polycurve::new(sides, Resolution::DEFAULT).unwrap()
}

/// The search for [`square`] in the plane `y = 0` at `x`, `pay` asked for its work.
fn search(path: &Path, x: f64, pay: Pay<'_>) -> Result<Option<Moved>, MakeError> {
    let plane = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
    let zone = Resolution::DEFAULT.zone().mm();
    let how = (Beside::Stays, true);
    carried_back(Profile::Chain(&square()), &plane, path, zone, how, pay)
}

#[test]
fn a_path_is_read_once_however_often_it_crosses_the_plane() {
    for n in [64, 128, 256, 512, 992] {
        let path = zigzag(n);
        let pieces = path.joints().count();
        // at the start and near the far end: once for the crossings, once for their stations
        for x in [0.0, 10.0 * f64::from(n) - 5.0] {
            let mut paid = 0;
            let mut pay = |work: usize| {
                paid += work;
                Ok(())
            };
            search(&path, x, &mut pay).unwrap();
            assert_eq!(paid, 4 + 2 * pieces, "{n} pieces from {x}");
        }
    }
}

#[test]
fn a_stop_during_the_search_ends_it() {
    let path = zigzag(992);
    let run = |stop_at: usize| {
        let mut asked = 0;
        let mut pay = |_| {
            asked += 1;
            if asked == stop_at {
                Err(Stopped.into())
            } else {
                Ok(())
            }
        };
        let made = search(&path, 9915.0, &mut pay).map(|_| ());
        (made, asked)
    };
    let (made, steps) = run(usize::MAX);
    assert!(made.is_ok() && steps > 10, "{made:?} in {steps}");
    for k in 1..=steps {
        assert_eq!(run(k), (Err(MakeError::Stopped(Stopped)), k));
    }
}

#[test]
fn of_two_crossings_equally_near_the_start_is_taken_else_the_first() {
    // legs up at 40, down at 10, up at -10 and down at -40, joined above and below
    let at = [
        [40.0, 0.0],
        [40.0, 30.0],
        [10.0, 30.0],
        [10.0, -10.0],
        [-10.0, -10.0],
        [-10.0, 30.0],
        [-40.0, 30.0],
        [-40.0, -30.0],
        [40.0, -30.0],
        [40.0, 0.0],
    ]
    .map(|[x, y]| Point3::new(x, y, 0.0));
    let lines: Vec<Piece> = (at.iter().zip(at.iter().skip(1)))
        .map(|(&from, &to)| Piece::Line { from, to })
        .collect();
    let path = Path::new(&lines, Resolution::DEFAULT).unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
    let found = |x: f64| first_near(&path, &plane, Point3::new(x, 0.0, 0.0));
    // midway between 10 and -10, and a hair to either side within the resolution
    for x in [0.0, 1e-9, -1e-9] {
        assert!((found(x).x - 10.0).abs() < 1e-12, "{x}");
    }
    assert!((found(-1.0).x + 10.0).abs() < 1e-12);
    // midway between the start's leg and the next
    assert!((found(25.0).x - 40.0).abs() < 1e-12);
}

/// Where a chain about `q` in `plane` is carried from.
fn first_near(path: &Path, plane: &Frame, q: Point3) -> Point3 {
    let pick = Pick::FirstWithin(Resolution::DEFAULT.zone().mm());
    let near = nearest_crossing(path, plane, q, pick, &mut |_| Ok(()));
    near.unwrap().unwrap().0.at
}

#[test]
fn an_arc_s_two_crossings_are_taken_in_the_order_the_path_meets_them() {
    // once round from (0, 20, 0): at -20 a quarter turn on, at 20 three quarters
    let round = |centre: Point3| {
        let arc = Piece::Arc {
            centre,
            axis: Vec3::Z.normalized().unwrap(),
            start: Point3::new(0.0, 20.0, 0.0),
            angle: core::f64::consts::TAU,
        };
        Path::new(&[arc], Resolution::DEFAULT).unwrap()
    };
    let level = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
    // through the same two points, leaning, so a centre not level with the start counts
    let leaning = Frame::new(Point3::ORIGIN, Vec3::Y + Vec3::Z, Vec3::X).unwrap();
    for (name, centre, plane) in [
        ("level", Point3::ORIGIN, &level),
        ("leaning", Point3::ORIGIN, &leaning),
        ("centre 5 up its axis", Point3::new(0.0, 0.0, 5.0), &leaning),
    ] {
        for x in [-3e-6, 0.0, 3e-6] {
            let at = first_near(&round(centre), plane, Point3::new(x, 0.0, 0.0));
            let right = Point3::new(-20.0, 0.0, 0.0);
            assert!(at.distance(right) < 1e-12, "{name} from {x}: {at:?}");
        }
    }
}

#[test]
fn the_start_is_held_to_the_nearest_crossing_and_not_to_the_one_taken() {
    // the start 1.6 zones farther than the nearest crossing, the last; one 0.8 farther between
    let (start, next) = (10.000_016, 10.000_008);
    let at = [
        [start, 0.0, 0.0],
        [start, 30.0, 0.0],
        [-next, 30.0, 0.0],
        [-next, -30.0, 0.0],
        [0.0, -30.0, 10.0],
        [0.0, 30.0, 10.0],
        [100.0, 30.0, 10.0],
        [100.0, -30.0, 10.0],
        [start, -30.0, 0.0],
        [start, 0.0, 0.0],
    ]
    .map(|[x, y, z]| Point3::new(x, y, z));
    let lines: Vec<Piece> = (at.iter().zip(at.iter().skip(1)))
        .map(|(&from, &to)| Piece::Line { from, to })
        .collect();
    let path = Path::new(&lines, Resolution::DEFAULT).unwrap();
    let moved = search(&path, 0.0, &mut |_| Ok(())).unwrap().unwrap();
    let by = moved.by.unwrap().length();
    assert!((by - next).abs() < 1e-9, "{by}");
}

/// A solid keeps the strictly nearest crossing, as 0.5.0 takes it: midway between two legs a hair
/// decides from which one it is swept, and which way the bends between carry it.
#[test]
fn a_solid_midway_between_two_legs_is_swept_from_the_nearer_by_a_hair() {
    let at = [
        [10.0, -40.0, 0.0],
        [10.0, 40.0, 0.0],
        [10.0, 40.0, 70.0],
        [-10.0, 40.0, 70.0],
        [-10.0, -40.0, 70.0],
        [-10.0, -40.0, 0.0],
        [-10.0, 40.0, 0.0],
    ]
    .map(|[x, y, z]| Point3::new(x, y, z));
    let lines: Vec<Piece> = (at.iter().zip(at.iter().skip(1)))
        .map(|(&from, &to)| Piece::Line { from, to })
        .collect();
    let path = Path::new(&lines, Resolution::DEFAULT).unwrap();
    let corners = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
    let corners = corners.map(|[x, y]| Point2::new(x, y));
    let sides = corners.iter().zip(corners.iter().cycle().skip(1));
    let sides = sides.map(|(a, b)| Segment::line(*a, *b)).collect();
    let section = Region::new(sides, vec![], Resolution::DEFAULT).unwrap();
    let zone = Resolution::DEFAULT.zone().mm();
    // the section's middle at the path's start, and the box's least and greatest x and z
    for (x, middle, low, high) in [
        (-6e-6, 10.0, [-1.0, -1.0], [11.0, 71.0]),
        (-3e-6, 10.0, [-1.0, -1.0], [11.0, 71.0]),
        (3e-6, -10.0, [-11.0, -1.0], [1.0, 61.0]),
    ] {
        let plane = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
        let (moved, _) = carried_to_start(&section, &plane, &path, zone, Beside::Stays)
            .unwrap()
            .unwrap();
        let points = moved.outer().segments().iter().map(Segment::start);
        let mean = points.fold(0.0, |sum, q| sum + q.x / 4.0);
        assert!((mean - middle).abs() < 1e-5, "{x}: middle {mean}");
        let body = with(Settings::new(), |cx| {
            let plain = PathFrame::Shaped(Shape::PLAIN);
            crate::sweep(&section, &plane, &path, &plain, cx).map(|m| m.body)
        });
        let body = body.0.unwrap();
        for (v, want) in [(Vec3::X, [low[0], high[0]]), (Vec3::Z, [low[1], high[1]])] {
            let along = body.vertices().map(|p| (p.point() - Point3::ORIGIN).dot(v));
            let got = along.fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], h| {
                [a.min(h), b.max(h)]
            });
            let off = (got[0] - want[0]).abs().max((got[1] - want[1]).abs());
            assert!(off < 1e-4, "{x} along {v:?}: {got:?} for {want:?}");
        }
    }
}

/// What `f` makes under `settings`, and the work it notes.
fn with<R>(settings: Settings, f: impl FnOnce(&mut Cx<'_>) -> R) -> (R, u64) {
    let (doc, stop) = (Document::default(), Stopping::new());
    let mut scratch = Scratch::new();
    let made = f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace));
    (made, scratch.charged())
}

/// The walls round a corner are made on what the placement before them left, not on a grant of
/// their own: a chain drawn part way needs what it needs drawn at the start, and its placement.
#[test]
fn an_open_chain_round_a_corner_is_placed_and_swept_on_one_balance() {
    let pieces = [
        Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(40.0, 0.0, 0.0),
        },
        Piece::Arc {
            centre: Point3::new(60.0, 0.0, 0.0),
            axis: Vec3::Z.normalized().unwrap(),
            start: Point3::new(40.0, 0.0, 0.0),
            angle: core::f64::consts::FRAC_PI_2,
        },
    ];
    let path = Path::new(&pieces, Resolution::DEFAULT).unwrap();
    let corners = [[-1.0, 0.0], [0.0, 1.0], [1.0, 0.0]].map(|[x, y]| Point2::new(x, y));
    let sides = corners.iter().zip(corners.iter().skip(1));
    let sides = sides.map(|(a, b)| Segment::line(*a, *b)).collect();
    let chain = Polycurve::new(sides, Resolution::DEFAULT).unwrap();
    let builds = |x: f64, limit: u64| {
        let plane = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
        with(Settings::new().with_budget(limit), |cx| {
            let plain = PathFrame::Shaped(Shape::PLAIN);
            crate::sweep_open(&chain, &plane, &path, &plain, cx).map(|_| ())
        })
        .0
    };
    // the least grant it builds on
    let least = |x: f64| {
        let (mut short, mut enough) = (0, 1 << 32);
        assert_eq!(builds(x, enough), Ok(()), "{x}");
        while enough - short > 1 {
            let mid = u64::midpoint(short, enough);
            if builds(x, mid).is_ok() {
                enough = mid;
            } else {
                short = mid;
            }
        }
        enough
    };
    let (at_start, part_way) = (least(0.0), least(8.0));
    assert!(at_start > 1, "the walls ask for work");
    // two segments, two pieces read and two walked
    assert_eq!(part_way, at_start + 6);
    assert!(builds(8.0, at_start + 5).is_err());
}
