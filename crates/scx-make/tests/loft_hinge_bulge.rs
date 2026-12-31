// Written for solidcorex. Apache-2.0.
//! A wall of a loft is left out for having no area only where all of it lies on the line its sides run
//! along (issue 1477, PR 2598): sections hinged on a side, of which an inner one's bulges.
//!
//! **Truth.** The sections are 10 mm high and turned about the x axis, their sides on it straight but
//! for the inner ones': a cubic whose two inner control points are `b` off the axis, at one and two
//! thirds of its width. The skin meets each section, so with `b` = 3 the wall on the hinge reaches
//! 2.25 mm past the axis in the inner section's plane: it has an area, the wall runs through the axis
//! and back, and there is no sound body. Built without that wall, three such sections gave
//! 1474.670512 mm3, the volume with a straight side, and four gave 1403.279554 for 1378.239959, both
//! with a clean full check.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::MakeError;
use scx_make::loft::{Loft, LoftError, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

/// The section `degrees` about the x axis over `x`, its side there a cubic that goes `b` off the axis,
/// or a line.
fn section(degrees: f64, x: [f64; 2], b: Option<f64>) -> Section {
    let (sin, cos) = fmath::sin_cos(degrees.to_radians());
    let frame = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -sin, cos), Vec3::X).unwrap();
    let [from, to] = x;
    let p = Point2::new;
    let third = (to - from) / 3.0;
    let side = match b {
        None => Segment::line(p(from, 0.0), p(to, 0.0)),
        Some(b) => Segment::Cubic {
            start: p(from, 0.0),
            c1: p(from + third, b),
            c2: p(to - third, b),
            end: p(to, 0.0),
        },
    };
    Section::new(
        frame,
        vec![
            side,
            Segment::line(p(to, 0.0), p(to, 10.0)),
            Segment::line(p(to, 10.0), p(from, 10.0)),
            Segment::line(p(from, 10.0), p(from, 0.0)),
        ],
    )
}

fn three(b: Option<f64>) -> Vec<Section> {
    vec![
        section(0.0, [0.0, 20.0], None),
        section(45.0, [1.0, 20.0], b),
        section(90.0, [2.0, 20.0], None),
    ]
}

fn four(b: Option<f64>) -> Vec<Section> {
    vec![
        section(0.0, [0.0, 20.0], None),
        section(30.0, [1.0, 19.5], b),
        section(60.0, [2.0, 19.0], b),
        section(90.0, [3.0, 18.5], None),
    ]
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

/// The volume of `body`, whose full check finds nothing.
#[track_caller]
fn sound(body: &Brep, what: &str) -> f64 {
    let doc = Document::default();
    let found = scx_check::check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(found.class, Class::Solid, "{what}");
    assert!(found.list.is_empty(), "{what}: {found:?}");
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    let tol = RelAccuracy::new(1e-10).unwrap();
    let v = volume(body, tol, &mut Scratch::new(), budget, stop);
    v.unwrap().value
}

/// Bulged by more than the resolution, either way, the wall is no line, and the loft is refused, from
/// whichever end the sections are given: as folded, or for what is found on the skin before that (walls
/// that cross, or that come back through an end).
#[test]
fn a_wall_that_bulges_off_the_hinge_is_not_left_out() {
    for b in [3.0, 1e-3, 1e-5] {
        for b in [b, -b] {
            for mut sections in [three(Some(b)), four(Some(b))] {
                for turned in [false, true] {
                    let what = format!("{} sections, {b}, {turned}", sections.len());
                    let got = lofted(&sections).map(|b| b.faces().count());
                    assert!(
                        matches!(got, Err(MakeError::Loft(LoftError::Refused(_)))),
                        "{what}: {got:?}"
                    );
                    sections.reverse();
                }
            }
        }
    }
}

/// Straight, and bulged so little that the whole wall stays within the resolution of the hinge, it is
/// left out: the body is the one of straight sides.
#[test]
fn a_wall_on_the_hinge_within_the_resolution_is_left_out() {
    for b in [None, Some(0.0), Some(2e-6), Some(-2e-6)] {
        let body = lofted(&three(b)).unwrap_or_else(|e| panic!("{b:?}: {e}"));
        assert_eq!(body.faces().count(), 5, "{b:?}");
        let v = sound(&body, &format!("{b:?}"));
        // The bulge holds less than 2e-6 times the hinge's 20 mm times the 16 mm the wall turns by.
        assert!((v - 1_474.670_512).abs() < 1e-3, "{b:?}: {v}");
    }
}

/// A side as far off the hinge as the resolution leaves a wall that wide, which stays, whichever
/// section comes first; one a little nearer leaves none.
#[test]
fn a_wall_as_wide_as_the_resolution_stays() {
    let raised = |h: f64| {
        let mut s = section(50.0, [0.0, 15.0], None);
        for side in &mut s.segments {
            let up = |p: Point2| Point2::new(p.x, p.y + h);
            *side = Segment::line(up(side.start()), up(side.end()));
        }
        s
    };
    for (h, faces) in [(1e-5, 6), (5e-6, 5)] {
        for swapped in [false, true] {
            let mut sections = [section(0.0, [0.0, 20.0], None), raised(h)];
            if swapped {
                sections.reverse();
            }
            let what = format!("{h}, {swapped}");
            let body = lofted(&sections).unwrap_or_else(|e| panic!("{what}: {e}"));
            assert_eq!(body.faces().count(), faces, "{what}");
            // Both rectangles 10 high, 50 degrees apart, the width going from 20 to 15.
            let v = sound(&body, &what);
            let want = 0.5 * 100.0 * fmath::sin_cos(50f64.to_radians()).0 * 17.5;
            assert!((v - want).abs() < 2e-3, "{what}: {v} {want}");
        }
    }
}
