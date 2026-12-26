// Written for solidcorex. Apache-2.0.
//! Row `PF8801`: a set-back corner of circular rounds changes evenly as its setback grows.
//!
//! The corner's patch is a polynomial surface of one degree, 9, at every setback. Until the row
//! it took the least degree from 3 to 9 whose certificate held, which steps with the setback
//! (on the box here 8 at 1.20 r, 6 from 1.21, 5 from 1.235), and the body jumped at each step.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, SetBack, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn block(sides: [f64; 3]) -> Brep {
    made::block(&Frame::WORLD, sides.map(mm), &Document::default())
        .unwrap()
        .body
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-11).unwrap();
    let mut budget = Budget::unlimited();
    volume(b, accuracy, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The volume of `body` with every edge at its corner `at` rounded `r` and set back `s` there,
/// a solid the check finds nothing against.
fn rounded(body: &Brep, at: Point3, r: f64, s: f64) -> f64 {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let corner = body
        .vertices()
        .find(|v| (v.point() - at).length() < 1e-9)
        .unwrap();
    let edges: Vec<EdgeId> = corner.edges().map(scx_brep::Edge::id).collect();
    assert_eq!(edges.len(), 3);
    let opts = BlendOptions {
        setbacks: edges
            .iter()
            .map(|&edge| SetBack {
                edge,
                vertex: Some(corner.id()),
                distance: mm(s),
            })
            .collect(),
        ..BlendOptions::default()
    };
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let out = blend_with(body, &asks, &opts, &mut cx)
        .unwrap_or_else(|e| panic!("r {r}, set back {s}: {e}"));
    assert_eq!(out.fills().len(), 1, "r {r}, set back {s}");
    let b = out.done.body;
    let found = scx_check::check(&b, &mut cx, Scope::Import).unwrap();
    assert_eq!(found.class, Class::Solid, "r {r}, set back {s}");
    assert!(found.is_clean(), "r {r}, set back {s}: {found:?}");
    vol(&b)
}

/// The volumes at equal steps of the setback lie on a curve that bends one way (a rise that
/// slows, then a fall), but for `slack`: a jump up or down between two of them bends it back.
#[track_caller]
fn bends_one_way(volumes: &[f64], slack: f64) {
    for (i, w) in volumes.windows(3).enumerate() {
        let bend = (w[2] - w[1]) - (w[1] - w[0]);
        assert!(bend <= slack, "at step {i}: {bend} in {volumes:?}");
    }
}

/// The user's case: a box, three edges rounded 2, set back 1.19 to 1.30 times that, 0.02 mm a
/// step. With the least certified degree it went down by 0.083 from 1.20 to 1.21, up by 0.098
/// and, from 1.23 to 1.24, down by 0.291 mm^3.
#[test]
fn a_box_corner_has_no_jump_as_its_setback_grows() {
    let body = block([60.0, 40.0, 20.0]);
    let volumes: Vec<f64> = (119..=130)
        .map(|k| {
            rounded(
                &body,
                Point3::new(60.0, 40.0, 20.0),
                2.0,
                f64::from(k) * 0.02,
            )
        })
        .collect();
    bends_one_way(&volumes, 1e-3);
}

/// Beside a curved wall, a quarter of a bar of radius 20, set back 1.35 to 1.5 times the
/// radius, 0.05 mm a step: it went down by 0.112 and up by 0.043 mm^3 in its first two steps.
#[test]
fn a_corner_beside_a_cylinder_has_no_jump_as_its_setback_grows() {
    let doc = Document::default();
    let q = Point2::new;
    let region = Region::new(
        vec![
            Segment::line(q(0.0, 0.0), q(20.0, 0.0)),
            Segment::arc(q(0.0, 0.0), q(20.0, 0.0), q(0.0, 20.0), Sense::Forward),
            Segment::line(q(0.0, 20.0), q(0.0, 0.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let span = Span::new(mm(0.0), mm(20.0));
    let body = made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body;
    let volumes: Vec<f64> = (0..7)
        .map(|i| {
            let s = 2.7 + 0.05 * f64::from(i);
            rounded(&body, Point3::new(20.0, 0.0, 20.0), 2.0, s)
        })
        .collect();
    bends_one_way(&volumes, 1e-3);
}

/// The same corner at another size is the same shape: what the rounds take off is `r^3` times
/// one number, from radius 0.5 to 20.
#[test]
fn a_corner_s_patch_has_one_shape_at_every_size() {
    let taken = |r: f64| {
        let l = 10.0 * r;
        let v = rounded(&block([l; 3]), Point3::new(l, l, l), r, 1.24 * r);
        1000.0 - v / (r * r * r)
    };
    let one = taken(1.0);
    for r in [0.5, 2.0, 5.0, 20.0] {
        let t = taken(r);
        assert!((t - one).abs() <= 1e-6, "r {r}: {t}, not {one}");
    }
}
