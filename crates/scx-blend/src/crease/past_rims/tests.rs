// Written for solidcorex. Apache-2.0.
//! What is behind a wall of a floor (row PF10771): read off a plane whose origin lies near or far off
//! along it, what the reading costs and how it halts, and who pays for the cut along the wall.

#![allow(clippy::panic, clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made;

use super::super::{CreaseError, half_of, paid};
use super::*;

/// Half the resolution, what the trim's lengths are held to.
const TOL: f64 = 5e-6;
/// How high the bodies are, along z.
const HIGH: f64 = 5.0;
/// An origin this far off along a wall takes a double's last place past the resolution.
const FAR: f64 = 1_099_511_627_776.0;

/// The body over `outline`, [`HIGH`] along z.
fn prism(outline: &[[f64; 2]]) -> Brep {
    let doc = Document::default();
    let at = |i: usize| {
        let [x, y] = outline[i % outline.len()];
        Point2::new(x, y)
    };
    let sides = (0..outline.len()).map(|i| Segment::line(at(i), at(i + 1)));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let span = made::Span::new(Length::from_mm(0.0), Length::from_mm(HIGH));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

/// The face of `body` whose outward normal is `out`, through `at`.
fn face(body: &Brep, at: Point3, out: Vec3) -> FaceId {
    let on = |f: &Face<'_>| {
        let Surface::Plane(p) = f.surface() else {
            return false;
        };
        crate::runout::outward(body, f.id()).is_some_and(|n| (n - out).length() < 1e-12)
            && (at - p.frame().origin()).dot(out).abs() < 1e-9
            && f.uses().any(|u| {
                let e = u.edge();
                [e.start(), e.end()]
                    .iter()
                    .any(|v| (v.point() - at).length() < 1e-9)
            })
    };
    let found: Vec<FaceId> = body.faces().filter(on).map(Face::id).collect();
    assert_eq!(found.len(), 1, "{at:?} {out:?}");
    found[0]
}

/// A floor whose side along `x + y = 0` has a corner standing `lug` along x out of it (or into the
/// floor): whether it lies behind that side, whose plane has its origin `far` along it and its own
/// normal away from the material or into it; the drawing as it is, or mirrored in the yz plane.
fn behind(lug: f64, far: f64, reversed: bool, mirrored: bool) -> bool {
    let side = if mirrored { -1.0 } else { 1.0 };
    let mut outline = [
        [10.0, -10.0],
        [1.0, -1.0],
        [lug, 0.0],
        [-1.0, 1.0],
        [-10.0, 10.0],
        [-10.0, -10.0],
    ]
    .map(|[x, y]| [side * x, y]);
    if !mirrored {
        outline.reverse();
    }
    let body = prism(&outline);
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let out = Vec3::new(side * half, half, 0.0);
    let floor = face(&body, Point3::new(side * 10.0, -10.0, HIGH), Vec3::Z);
    let wall = face(&body, Point3::new(side * 10.0, -10.0, HIGH), out);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut read = Floor::read(&body, floor, &mut budget, &stop)
        .unwrap()
        .unwrap();
    let k = read.walls.iter().position(|w| w.face == wall).unwrap();
    // the same plane, its frame's origin moved along it
    let normal = if reversed { -out } else { out };
    let frame = Frame::new(Point3::new(side * far, -far, 0.0), normal, Vec3::Z).unwrap();
    let w = &mut read.walls[k];
    let level = Level::over(&Plane::new(frame), out);
    w.side = Side::Flat {
        plane: (frame.origin(), out),
        base: level.height(read.from),
        level,
    };
    read.behind(k, TOL, &mut budget, &stop).unwrap()
}

/// A corner 3.5e-5 out of a wall is in front of it however far off along the wall its plane's origin
/// lies, where the plain sum gives it no height at all; one as far in is behind it.
#[test]
fn a_lug_past_a_wall_is_seen_from_an_origin_far_off() {
    // the plain sum, which this is here for
    let n = Vec3::new(
        core::f64::consts::FRAC_1_SQRT_2,
        core::f64::consts::FRAC_1_SQRT_2,
        0.0,
    );
    let plain = |far: f64| (Point3::new(5e-5, 0.0, 0.0) - Point3::new(far, -far, 0.0)).dot(n);
    assert!(plain(0.0) > 3.5e-5 && plain(FAR) == 0.0);
    for far in [0.0, FAR, -FAR] {
        for reversed in [false, true] {
            for mirrored in [false, true] {
                let what = format!("{far} {reversed} {mirrored}");
                assert!(!behind(5e-5, far, reversed, mirrored), "lug: {what}");
                assert!(behind(-5e-5, far, reversed, mirrored), "clear: {what}");
            }
        }
    }
}

/// A plate of `n` equal sides.
fn plate_of(n: u32) -> Brep {
    let turn = core::f64::consts::TAU / f64::from(n);
    let corner = |k: u32| {
        let a = turn * f64::from(k);
        [10.0 * fmath::cos(a), 10.0 * fmath::sin(a)]
    };
    prism(&(0..n).map(corner).collect::<Vec<_>>())
}

/// A floor is read in work that grows with its rims and each wall held to it in as much again, once
/// however often it is asked. No short grant and no stop, set before or after the reading, answers.
#[test]
fn a_floor_is_read_in_even_work_and_no_halt_answers_for_it() {
    let read = |n: u32, budget: &mut Budget, stop: &Stop, late: Option<&Stop>| {
        let body = plate_of(n);
        let top = face(&body, Point3::new(10.0, 0.0, HIGH), Vec3::Z);
        let mut floor = Floor::read(&body, top, budget, stop)?.unwrap();
        assert_eq!(floor.walls.len() as u64, u64::from(n));
        let first = budget.used();
        for _ in 0..3 {
            assert!(floor.behind(0, TOL, budget, late.unwrap_or(stop))?);
        }
        Ok::<_, InsertError>((first, budget.used() - first))
    };
    let stop = Stop::new();
    let work = [16, 32, 64].map(|n| read(n, &mut Budget::unlimited(), &stop, None).unwrap());
    // a rim and its two fins, then a corner
    assert_eq!(work, [16, 32, 64].map(|n| (3 * n, n)));
    for grant in 0..64 {
        let short = read(16, &mut Budget::new(grant), &stop, None);
        assert_eq!(matches!(short, Err(InsertError::Exhausted(_))), grant < 64);
    }
    assert!(read(16, &mut Budget::new(64), &stop, None).is_ok());
    let set = Stop::new();
    set.set();
    for (first, late) in [(&set, None), (&stop, Some(&set))] {
        let stopped = read(16, &mut Budget::unlimited(), first, late);
        assert!(matches!(stopped, Err(InsertError::Stopped)), "{stopped:?}");
    }
}

/// A round plate of radius 10 with a hole of `n` equal sides through it, its corners 5 from the axis.
fn washer(n: u32) -> Brep {
    let doc = Document::default();
    let turn = core::f64::consts::TAU / f64::from(n);
    let at = |k: u32| {
        let a = -turn * f64::from(k);
        Point2::new(5.0 * fmath::cos(a), 5.0 * fmath::sin(a))
    };
    let hole = (0..n).map(|k| Segment::line(at(k), at(k + 1))).collect();
    let round = Segment::circle(Point2::new(0.0, 0.0), 10.0, Sense::Forward);
    let region = Region::new(vec![round], vec![hole], doc.resolution()).unwrap();
    let span = made::Span::new(Length::from_mm(0.0), Length::from_mm(HIGH));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

/// A round side is asked of every corner of the floor once, in work that grows as the corners do; every
/// short grant and every stop comes out as itself (row PF13512).
#[test]
fn a_round_side_is_asked_of_every_corner_on_the_budget() {
    let read = |n: u32, budget: &mut Budget, stop: &Stop, late: Option<&Stop>| {
        let body = washer(n);
        let top = face(&body, Point3::new(5.0, 0.0, HIGH), Vec3::Z);
        let mut floor = Floor::read(&body, top, budget, stop)?.unwrap();
        let k = floor
            .walls
            .iter()
            .position(|w| matches!(w.side, Side::Round { .. }))
            .unwrap();
        let first = budget.used();
        for _ in 0..3 {
            assert!(floor.behind(k, TOL, budget, late.unwrap_or(stop))?);
        }
        Ok::<_, InsertError>((first, budget.used() - first))
    };
    let stop = Stop::new();
    let [small, large] = [16, 64].map(|n| read(n, &mut Budget::unlimited(), &stop, None).unwrap());
    // a rim and its two fins, then a corner; the round rim is one more of each
    assert_eq!((small.0, large.0), (3 * 17, 3 * 65));
    assert_eq!(large.1 - small.1, 48);
    let whole = small.0 + small.1;
    for grant in 0..whole {
        let short = read(16, &mut Budget::new(grant), &stop, None);
        assert!(
            matches!(short, Err(InsertError::Exhausted(_))),
            "{grant}: {short:?}"
        );
    }
    assert!(read(16, &mut Budget::new(whole), &stop, None).is_ok());
    let set = Stop::new();
    set.set();
    for (first, late) in [(&set, None), (&stop, Some(&set))] {
        let stopped = read(16, &mut Budget::unlimited(), first, late);
        assert!(matches!(stopped, Err(InsertError::Stopped)), "{stopped:?}");
    }
}

/// What a rim's circle stands out of a side whose axis is square to it to rounding only holds every
/// point of it: where the side widens by as much as it rises, a large circle's far point is out by more
/// than the resolution (row PF13512).
#[test]
fn a_circle_leaning_off_a_round_side_is_held_whole() {
    let wide = 20_000.0;
    let centre = Point3::new(0.0, 0.0, 0.0);
    let axis = Vec3::new(9e-10, 0.0, 1.0);
    let circle = scx_curve::Circle::new(Frame::WORLD, Length::from_mm(wide), Sense::Forward);
    let circle = Curve::Circle(circle.unwrap());
    for tan in [1.0, -1.0, 0.0] {
        let side = Side::Round {
            origin: centre,
            axis,
            radius: wide,
            tan,
            base: between(centre, centre),
        };
        let over = (Extent1d::new(0.0, 1.0).unwrap(), centre);
        let most = side
            .bulge(
                centre,
                &circle,
                over,
                TOL,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .unwrap();
        let out = [wide, -wide].map(|x| side.height(between(Point3::new(x, 0.0, 0.0), centre)).lo);
        let far = out[0].max(out[1]);
        assert!(far <= most && most <= far + 1e-9, "{tan}: {far} {most}");
        assert_eq!(most > 1e-5, tan != 0.0, "{tan}: {most}");
    }
}

/// The cut along a wall is on its caller's budget, built or not, and leaves nothing in the scratch
/// for another to count: with all but one unit of its work it is out of budget.
/// The cut along a wall is on its caller's budget, built or not, and the scratch holds it once, with
/// nothing left there for another to count: with all but one unit of its work it is out of budget.
#[test]
fn the_cut_along_a_wall_is_paid_on_both_ways_out() {
    let doc = Document::default();
    let block = plate_of(4);
    let cut = |grant: u64| {
        let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = Budget::new(grant);
        let at = Point3::new(1.0, 0.0, 1.0);
        let made = paid(&mut budget, &mut cx, |cx| {
            half_of(&block, at, -Vec3::X, Vec3::Y, 100.0, cx)
        });
        assert_eq!(scratch.unreported(), 0, "{grant}");
        assert_eq!(
            (scratch.charged(), budget.uncounted()),
            (budget.used(), 0),
            "{grant}"
        );
        (made, budget.used())
    };
    let (made, work) = cut(u64::MAX);
    assert!(made.is_ok() && work > 0);
    assert_eq!(cut(work).1, work);
    let (short, spent) = cut(work - 1);
    assert!(matches!(short, Err(CreaseError::Exhausted(_))), "{short:?}");
    assert!(spent >= work - 1, "{spent} of {work}");
}
