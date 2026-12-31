// Written for solidcorex. Apache-2.0.
//! Lofts between two sections hinged on a side (issue 1477): both have a side on the line their
//! planes cross in, of another length. The wall between those two sides has no area and is no face;
//! the caps meet in the edge both sides cover, and what one side has more is an edge between its cap
//! and the wall beside it.
//!
//! **Truth.** With the hinge along x, a point of the solid is at height `t` (0 to 1) along the line
//! between the sections' like points at `v`: `x` runs over the width `w(v)`, linear between the two,
//! and the rest is `t ((1 - v) h0 e0 + v h1 e1)`, `e0` and `e1` the directions out of the hinge. So
//! the volume is `h0 h1 sin(angle) / 2 (w0 + w1) / 2`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Findings, Scope, Undecided};
use scx_make::MakeError;
use scx_make::loft::{Loft, LoftError, LoftRefusal, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, face_area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

/// Where the hinge is: a point of it, its direction and the way out of it in the first plane.
#[derive(Clone, Copy)]
struct Hinge {
    at: Point3,
    along: Vec3,
    out: Vec3,
}

const X_AXIS: Hinge = Hinge {
    at: Point3::ORIGIN,
    along: Vec3::X,
    out: Vec3::Y,
};

/// The rectangle over `x` of the hinge and `h` out of it, turned `degrees` about it, drawn from its
/// corner `first`.
fn rectangle(hinge: Hinge, degrees: f64, x: [f64; 2], h: f64, first: usize) -> Section {
    let (sin, cos) = fmath::sin_cos(degrees.to_radians());
    let out = hinge.out * cos + hinge.along.cross(hinge.out) * sin;
    let frame = Frame::new(hinge.at, hinge.along.cross(out), hinge.along).unwrap();
    let mut p = [[x[0], 0.0], [x[1], 0.0], [x[1], h], [x[0], h]].map(|q| Point2::new(q[0], q[1]));
    p.rotate_left(first);
    let sides = (0..4).map(|i| Segment::line(p[i], p[(i + 1) % 4]));
    Section::new(frame, sides.collect())
}

fn lofted(sections: &[Section]) -> Result<Brep, MakeError> {
    let doc = Document::default();
    loft(
        sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    )
    .map(|m| m.body)
}

/// The full check finds nothing, every face has an area, and the volume is `want`.
#[track_caller]
fn is_right(body: &Brep, want: f64, what: &str) {
    let found = checked(body);
    assert!(found.is_clean(), "{what}: {found:?}");
    has_size(body, want, what);
}

fn checked(body: &Brep) -> Findings {
    let doc = Document::default();
    let found = scx_check::check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(found.class, Class::Solid);
    found
}

/// Every face has an area, and the volume is `want`.
#[track_caller]
fn has_size(body: &Brep, want: f64, what: &str) {
    let tol = RelAccuracy::new(1e-10).unwrap();
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    let v = volume(body, tol, &mut Scratch::new(), budget, stop)
        .unwrap()
        .value;
    assert!(
        (v - want).abs() <= 1e-9 * want,
        "{what}: {v} against {want}"
    );
    for f in body.faces() {
        let a = face_area(f, tol, &mut Scratch::new(), budget, stop)
            .unwrap()
            .value;
        assert!(a > 1.0, "{what}: a face of {a} mm2");
    }
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The issue's rectangles, 20 x 10 and 15 x 10, 45 degrees apart: 618.71843353823 mm3 in five
/// faces, wherever each is drawn from and in either order. They share a corner of the hinge.
#[test]
fn two_rectangles_hinged_on_a_side_make_a_wedge() {
    let want = 618.718_433_538_23;
    for first in 0..4 {
        for second in 0..4 {
            let what = format!("drawn from {first} and {second}");
            let long = rectangle(X_AXIS, 0.0, [0.0, 20.0], 10.0, first);
            let short = rectangle(X_AXIS, 45.0, [0.0, 15.0], 10.0, second);
            for sections in [[long.clone(), short.clone()], [short, long]] {
                let body = lofted(&sections).unwrap_or_else(|e| panic!("{what}: {e}"));
                is_right(&body, want, &what);
                assert_eq!(counts(&body), [5, 10, 7], "{what}");
            }
        }
    }
}

/// The two sides anywhere on the hinge while they cover a stretch of it together: the one inside
/// the other, past it at one end, and at a common corner at either end.
#[test]
fn the_sides_may_lie_anywhere_on_the_hinge() {
    for (x, y, corners) in [
        ([-10.0, 10.0], [-7.5, 7.5], 8),
        ([-7.5, 7.5], [-10.0, 10.0], 8),
        ([0.0, 20.0], [5.0, 25.0], 8),
        ([5.0, 25.0], [0.0, 20.0], 8),
        ([0.0, 20.0], [5.0, 20.0], 7),
        ([0.0, 20.0], [0.0, 20.0], 6),
    ] {
        for (degrees, h) in [
            (45.0, [10.0, 10.0]),
            (90.0, [10.0, 4.0]),
            (135.0, [6.0, 9.0]),
        ] {
            let what = format!("{x:?} and {y:?} at {degrees}, {h:?} out");
            let sections = [
                rectangle(X_AXIS, 0.0, x, h[0], 0),
                rectangle(X_AXIS, degrees, y, h[1], 0),
            ];
            let body = lofted(&sections).unwrap_or_else(|e| panic!("{what}: {e}"));
            let width = 0.5 * (x[1] - x[0] + y[1] - y[0]);
            let sin = fmath::sin(degrees.to_radians());
            is_right(&body, 0.5 * h[0] * h[1] * sin * width, &what);
            // a vertex more is an edge more
            assert_eq!(counts(&body), [5, corners + 3, corners], "{what}");
        }
    }
}

/// The hinge askew in space and far from the origin. Where the longer side ends, the wall beside it
/// and its cap have two edges in common and so one tangent plane at that corner. Off the axes the
/// corner is there to rounding only, and the full check may then leave that pair undecided at the
/// corner (a limit of the check, not of the body); it finds nothing else.
#[test]
fn the_hinge_may_run_anywhere() {
    let unit = |v: Vec3| Vec3::from(v.normalized().unwrap());
    let along = unit(Vec3::new(1.0, 2.0, -0.5));
    let out = unit(along.cross(Vec3::new(0.3, -0.2, 1.0)));
    for at in [
        Point3::new(3.0, -7.0, 11.0),
        Point3::new(900.0, 400.0, -700.0),
    ] {
        let hinge = Hinge { at, along, out };
        let sections = [
            rectangle(hinge, 0.0, [0.0, 20.0], 10.0, 1),
            rectangle(hinge, 45.0, [0.0, 15.0], 10.0, 3),
        ];
        let body = lofted(&sections).unwrap();
        has_size(&body, 618.718_433_538_23, &format!("{at:?}"));
        let found = checked(&body);
        assert!(found.list.is_empty(), "{at:?}: {found:?}");
        let pairs = found.undecided.iter().map(|u| match u {
            Undecided::SsiRefused { a, b, .. } | Undecided::FacesCross { a, b, .. } => [*a, *b],
            other => panic!("{at:?}: {other:?}"),
        });
        let corner = at + along * 20.0;
        let has = |f: FaceId| {
            let f = body.face(f).unwrap();
            let mut on = f
                .loops()
                .flat_map(scx_brep::Loop::uses)
                .map(|u| u.start().point());
            on.any(|p| p.distance(corner) < 1e-9)
        };
        let pairs: Vec<_> = pairs.collect();
        assert!(pairs.len() <= 1, "{at:?}: {found:?}");
        assert!(pairs.iter().flatten().all(|&f| has(f)), "{at:?}: {found:?}");
    }
}

/// Sides on the hinge that cover no stretch of it together, apart or meeting in a point, have no
/// edge for the caps to meet in, and three sections on it are more than two caps: refused by name.
/// (Two sides apart were built, their wall of no area a face that the full check finds.)
#[test]
fn sides_that_share_no_stretch_of_the_hinge_are_refused() {
    let one = |degrees, x, first| rectangle(X_AXIS, degrees, x, 10.0, first);
    for first in 0..4 {
        for (a, b) in [
            ([0.0, 10.0], [10.0, 20.0]),
            ([0.0, 10.0], [12.0, 20.0]),
            ([12.0, 20.0], [0.0, 10.0]),
        ] {
            let sections = [one(0.0, a, 0), one(45.0, b, first)];
            let e = lofted(&sections).map(|b| counts(&b)).unwrap_err();
            let MakeError::Loft(LoftError::Refused(LoftRefusal::Folded { .. })) = e else {
                panic!("{a:?}, {b:?}, {first}: {e:?}");
            };
        }
        let sections = [
            one(0.0, [0.0, 20.0], 0),
            one(45.0, [0.0, 15.0], first),
            one(90.0, [0.0, 20.0], 0),
        ];
        let e = lofted(&sections).map(|b| counts(&b)).unwrap_err();
        let MakeError::Loft(LoftError::Refused(LoftRefusal::SectionsMeet { .. })) = e else {
            panic!("three, {first}: {e:?}");
        };
    }
}

/// Sections between the first and the last whose sides run off the hinge and back to it: the wall
/// leaves the line and comes back to it, a flap of no thickness through three sections (all of it lies
/// in the plane of the middle one) and a lobe turned inside out through four. No body has it. It was
/// left out unsaid, so that three sections gave 1474.670512 mm3, the volume with straight sides, in
/// five faces with nothing for the check to find, and four 1403.279554 of the 1378.239959 their
/// walls go round.
#[test]
fn a_wall_that_bows_off_the_hinge_between_the_sections_is_refused() {
    let bowed = |degrees: f64, x: [f64; 2], by: f64| {
        let mut s = rectangle(X_AXIS, degrees, x, 10.0, 0);
        let third = (x[1] - x[0]) / 3.0;
        s.segments[0] = Segment::Cubic {
            start: Point2::new(x[0], 0.0),
            c1: Point2::new(x[0] + third, by),
            c2: Point2::new(x[1] - third, by),
            end: Point2::new(x[1], 0.0),
        };
        s
    };
    let at = |k: usize, count: usize, right: f64, by: f64| {
        let i = f64::from(u32::try_from(k).unwrap());
        let (degrees, x) = (
            if count == 3 { 45.0 } else { 30.0 } * i,
            [i, 20.0 - right * i],
        );
        if k == 0 || k + 1 == count {
            rectangle(X_AXIS, degrees, x, 10.0, 0)
        } else {
            bowed(degrees, x, by)
        }
    };
    for (count, right) in [(3, 0.0), (3, 0.5), (4, 0.0), (4, 0.5)] {
        for by in [-3.0, -1.0, -1e-3, -3e-5] {
            let sections: Vec<Section> = (0..count).map(|k| at(k, count, right, by)).collect();
            let e = lofted(&sections).map(|b| counts(&b)).unwrap_err();
            let MakeError::Loft(LoftError::Refused(LoftRefusal::Folded { .. })) = e else {
                panic!("{count} {right} {by}: {e:?}");
            };
        }
        // On the hinge to the resolution it is the wedge, its wall left out as between two sections.
        let sections: Vec<Section> = (0..count).map(|k| at(k, count, right, -1e-7)).collect();
        let body = lofted(&sections).unwrap_or_else(|e| panic!("{count} {right}: {e}"));
        assert_eq!(body.faces().count(), 5);
        assert!(checked(&body).is_clean(), "{count} {right}");
    }
}
