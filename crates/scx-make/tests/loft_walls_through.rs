// Written for solidcorex. Apache-2.0.
//! Lofts whose skin passes through itself between the sections, away from any rail two walls
//! share: refused by name, with the place and a size (rows `PF10009`, `PF10010`, `PF10040`).
//!
//! **Truth, for circles on one axis.** The wall is a planar curve turned about the axis, so it
//! crosses itself where the curve does. The curve is known without the kernel: the cubic through
//! the points `(r, z)` of the circles, leaving either end along the straight step to its
//! neighbour, at parameters that are the mean over a circle's nine control points of the
//! normalised way from section to section (5/9 at the circle, 4/9 at its square's corners, `r`
//! times the root of 2). Solved apart from here, its loop for the circles below shrinks as the last
//! one is raised: it crosses at `(5.23660, 16.47122)` for a height of 17, is 0.027 long and
//! 0.0002 deep at 17.98, 0.000034 deep at 18, and gone at 18.01. Turned about the axis it holds the volume given.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Document, Located, Locus};
use scx_check::Scope;
use scx_make::MakeError;
use scx_make::loft::{Loft, LoftError, LoftFaces, LoftRefusal, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, UnitVec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

/// The world, and a place far off and turned.
fn places() -> [Frame; 2] {
    let v = Vec3::new;
    [
        Frame::new(Point3::ORIGIN, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap(),
        Frame::new(
            Point3::new(9000.0, -7000.0, 4000.0),
            v(2.0, 3.0, 6.0),
            v(3.0, -2.0, 0.0),
        )
        .unwrap(),
    ]
}

/// A section at the height `z` in `place`.
fn level(place: &Frame, z: f64, outline: Vec<Segment>) -> Section {
    let at = place.to_world(Point3::new(0.0, 0.0, z));
    let [up, x] = [Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)];
    let frame = Frame::new(at, place.dir_to_world(up), place.dir_to_world(x)).unwrap();
    Section::new(frame, outline)
}

fn circle(r: f64) -> Vec<Segment> {
    vec![Segment::circle_from(
        Point2::ORIGIN,
        r,
        UnitVec2::X,
        Sense::Forward,
    )]
}

/// A slot along x: `x` the middles of its two ends, `y` its two sides.
fn slot(x: [f64; 2], y: [f64; 2]) -> Vec<Segment> {
    let p = Point2::new;
    let m = f64::midpoint(y[0], y[1]);
    let end = |x: f64, from: f64, to: f64| Segment::Arc {
        centre: p(x, m),
        start: p(x, from),
        end: p(x, to),
        sense: Sense::Forward,
    };
    vec![
        Segment::line(p(x[0], y[0]), p(x[1], y[0])),
        end(x[1], y[0], y[1]),
        Segment::line(p(x[1], y[1]), p(x[0], y[1])),
        end(x[0], y[1], y[0]),
    ]
}

fn made(sections: &[Section]) -> Result<scx_make::Made<LoftFaces>, LoftRefusal> {
    let doc = Document::default();
    match loft(
        sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    ) {
        Ok(made) => Ok(made),
        Err(MakeError::Loft(LoftError::Refused(e))) => Err(e),
        Err(e) => panic!("{e:?}"),
    }
}

/// Where two parts of the skin are said to cross, and by how much at least.
fn through(sections: &[Section]) -> (Point3, f64) {
    match made(sections).map(|_| ()) {
        Err(LoftRefusal::PassesThrough { place, by }) => (place, by),
        other => panic!("{other:?}"),
    }
}

/// The loft is built, of the volume `want`.
fn holds(sections: &[Section], want: f64) {
    let body = made(sections).unwrap().body;
    let to = RelAccuracy::new(1.0e-10).unwrap();
    let (mut scratch, mut all) = (Scratch::new(), Budget::unlimited());
    let got = volume(&body, to, &mut scratch, &mut all, &Stop::new()).unwrap();
    assert!((got.value - want).abs() < 1.0e-8 * want, "{}", got.value);
}

/// Five circles on one axis, the last at the height `top`.
fn stack(place: &Frame, top: f64) -> Vec<Section> {
    [
        (16.0, 0.0),
        (20.0, 1.0),
        (13.0, 13.5),
        (5.0, 16.5),
        (28.0, top),
    ]
    .into_iter()
    .map(|(r, z)| level(place, z, circle(r)))
    .collect()
}

#[test]
fn a_round_wall_that_loops_is_refused_where_it_crosses() {
    for place in places() {
        for (top, r, z) in [
            (17.0, 5.236_597, 16.471_217),
            (17.4, 4.833_068, 16.518_243),
            (17.8, 4.447_412, 16.554_006),
            (17.9, 4.351_456, 16.561_526),
            (17.98, 4.274_738, 16.567_144),
        ] {
            let (at, by) = through(&stack(&place, top));
            let at = place.to_local(at);
            // The truth is read off a polyline of 8000 parts.
            assert!(
                (fmath::hypot(at.x, at.y) - r).abs() < 1.0e-4,
                "{top}: {at:?}"
            );
            assert!((at.z - z).abs() < 1.0e-4, "{top}: {at:?}");
            assert!(by > 2.0e-5, "{top}: {by}");
        }
    }
}

#[test]
fn a_round_wall_that_nearly_loops_is_built() {
    let doc = Document::default();
    for place in places() {
        // 19322.680 off a polyline whose chords lose less than 1e-6 of it. Nearer 18 the turn is so
        // tight that the check lists it.
        let body = made(&stack(&place, 20.0)).unwrap().body;
        let report = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(report.is_clean(), "{report:?}");
        let v = volume(
            &body,
            RelAccuracy::new(1.0e-9).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!((v.value - 19_322.680).abs() < 0.02, "{}", v.value);
    }
}

/// Five slots, the middle one far to a side of its neighbours and close above the second. The
/// second's end is past the third's other end, so the wall swings out and back within a height of
/// 1 and goes through itself; it is made again. solidcore's wall (pin ad0b97bd24) holds
/// 29531.409871, and so does `loft_capped`'s, which joins the slots' curves in the order given;
/// `loft` joins them by where they lie.
#[test]
fn a_slot_that_swings_out_and_back_is_made_again() {
    for place in places() {
        let sections = [
            ([-13.0, 13.0], [-50.0, 0.0], 0.0),
            ([-5.0, 3.0], [-4.0, 1.0], 20.0),
            ([-45.0, -35.0], [0.0, 5.0], 21.0),
            ([-3.0, 7.0], [-7.0, 8.0], 31.0),
            ([-15.0, 1.0], [-5.0, 5.0], 41.0),
        ]
        .map(|(x, y, z)| level(&place, z, slot(x, y)));
        holds(&sections, 29_647.046_019_289);
    }
}

/// Three equal circles, the second far off and turned over, the third beside the first: the tube
/// goes out and comes back through itself.
#[test]
fn a_tube_that_comes_back_through_itself_is_refused() {
    let v = Vec3::new;
    let at = |o: Point3, z: Vec3, x: Vec3| Section::new(Frame::new(o, z, x).unwrap(), circle(3.0));
    let sections = [
        at(Point3::ORIGIN, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        at(
            Point3::new(-17.0, -58.0, 3.0),
            v(-0.027, -0.09, -0.995_575),
            v(0.838_786, -0.543_802, 0.026_748),
        ),
        at(
            Point3::new(2.7, -0.9, -1.2),
            v(0.0625, 0.21, 0.9757),
            v(0.998, -0.0067, -0.0625),
        ),
    ];
    let (place, by) = through(&sections);
    assert!(by > 2.0e-5, "{by}");
    // The error gives the place as data too.
    let doc = Document::default();
    let error = loft(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap_err();
    assert_eq!(error.loci(), [Locus::Point(place)]);
}

/// Walls that loop within a tenth of the way between two sections, 0.006 and 0.01 deep on a mesh of
/// the body made without the refusal: smaller than a cell of the search's first mesh, so they are
/// found only where that starts fine enough.
#[test]
fn a_wall_with_a_small_loop_is_refused() {
    let slot = |l: f64, r: f64| slot([-l, l], [-r, r]);
    for place in places() {
        let at = |x: f64, y: f64, z: f64, shape: Vec<Segment>| {
            let o = place.to_world(Point3::new(x, y, z));
            let way = |v: Vec3| place.dir_to_world(v);
            let frame = Frame::new(o, way(Vec3::Z), way(Vec3::X)).unwrap();
            Section::new(frame, shape)
        };
        let circles = [
            at(-4.5, 2.6, 0.0, circle(3.4)),
            at(2.4, 3.3, 15.6, circle(5.2)),
            at(1.8, -0.5, 17.0, circle(3.2)),
            at(5.1, 1.4, 29.4, circle(3.4)),
            at(-2.0, -2.9, 30.2, circle(4.7)),
        ];
        let slots = [
            at(-0.7, -0.2, 0.0, slot(3.5, 2.6)),
            at(0.1, -0.9, 27.0, slot(3.7, 3.1)),
            at(0.4, 0.1, 35.6, slot(2.7, 3.9)),
            at(0.1, 0.6, 41.9, slot(3.3, 2.8)),
        ];
        // The circles' wall is seen to, and made again: solidcore's volume (pin ad0b97bd24).
        holds(&circles, 1_666.187_773_725);
        let (_, by) = through(&slots);
        assert!(by > 2.0e-5, "{by}");
    }
}
