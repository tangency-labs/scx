// Written for solidcorex. Apache-2.0.
//! A tool with spline walls whose rim lies in the plate's face, cut from the plate (PF7411,
//! the pin's #30405, tangency-labs/solidcraft#25632): the least form of the pin cases
//! `booleans/25632-square-spline-flare` and `-synthetic-spline-flare`.
//!
//! The tool is a prism along z: a bar 8 wide and 1 high standing on the plate's top `y = 0`,
//! and under it two walls `x = +-(4 - 3 v)`, `y(v) = 0.006 v - 3.012 v^2 + 1.006 v^3`, down to
//! `y = -2` at `v = 1`. Each wall leaves the rim upwards, 3.0e-6 at most above the plate (under
//! the resolution), and crosses the plate's top for good at `v = t`, 1.993e-3: the strip
//! between lies on the plate's top.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::block;

const LENGTH: f64 = 20.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The tool in `frame`, past the plate's ends by 2.
fn flare(frame: &Frame) -> Brep {
    let p = Point2::new;
    let cubic = |a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]| Segment::Cubic {
        start: p(a[0], a[1]),
        c1: p(b[0], b[1]),
        c2: p(c[0], c[1]),
        end: p(d[0], d[1]),
    };
    let line = |a: [f64; 2], b: [f64; 2]| Segment::line(p(a[0], a[1]), p(b[0], b[1]));
    let outer = vec![
        line([4.0, 0.0], [4.0, 1.0]),
        line([4.0, 1.0], [-4.0, 1.0]),
        line([-4.0, 1.0], [-4.0, 0.0]),
        cubic([-4.0, 0.0], [-3.0, 0.002], [-2.0, -1.0], [-1.0, -2.0]),
        line([-1.0, -2.0], [1.0, -2.0]),
        cubic([1.0, -2.0], [2.0, -1.0], [3.0, 0.002], [4.0, 0.0]),
    ];
    let doc = Document::default();
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let half = LENGTH / 2.0 + 2.0;
    extrude(
        &region,
        frame,
        Span::new(mm(-half), mm(half)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The volume the tool takes from the plate: its width `2 (4 - 3 v)` over `-y'(v) dv` from
/// `t`, the root of `y` past the rim, to 1.
fn taken() -> f64 {
    let t = (3.012 - f64::sqrt(3.012 * 3.012 - 4.0 * 1.006 * 0.006)) / 2.012;
    let whole = |v: f64| v * (-0.024 + v * (12.057 + v * (-10.048 + v * 2.2635)));
    2.0 * LENGTH * (whole(1.0) - whole(t))
}

#[test]
fn a_spline_flare_cuts_the_plate_at_its_rim() {
    let doc = Document::default();
    let turned = Frame::new(
        Point3::new(31.0, -7.0, 12.0),
        Vec3::new(0.3, -0.4, 0.8),
        Vec3::new(0.9, 0.1, 0.2),
    )
    .unwrap();
    let straight = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let mut failed = Vec::new();
    for (pose, frame) in [("straight", straight), ("turned", turned)] {
        let along = |d: UnitVec3, by: f64| d.as_vec() * by;
        let corner = frame.origin()
            + along(frame.x(), -10.0)
            + along(frame.y(), -3.0)
            + along(frame.z(), -LENGTH / 2.0);
        let plate = block(
            &Frame::new(corner, frame.z().as_vec(), frame.x().as_vec()).unwrap(),
            [20.0, 3.0, LENGTH].map(mm),
            &doc,
        )
        .unwrap()
        .body;
        cut_by_the_flare(pose, &plate, &flare(&frame), &mut failed);
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// `plate` less `tool`, in both modes, as drawn and with one or both as NURBS: one clean
/// solid of the closed form's volume.
fn cut_by_the_flare(pose: &str, plate: &Brep, tool: &Brep, failed: &mut Vec<String>) {
    let doc = Document::default();
    let twin = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    let (plate_net, tool_net) = (twin(plate), twin(tool));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (name, a, b) in [
            ("as drawn", plate, tool),
            ("plate a net", &plate_net, tool),
            ("tool a net", plate, &tool_net),
            ("both nets", &plate_net, &tool_net),
        ] {
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let what = format!("{pose}, {proofs:?}, {name}");
            match boolean(a, b, BooleanOp::Subtract, &mut cx) {
                Ok(done) => {
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let r = scx_check::check(&done.body, &mut cx, Scope::Full).unwrap();
                    assert_eq!(r.class, Class::Solid, "{what}: {r:?}");
                    assert!(r.list.is_empty() && r.undecided.is_empty(), "{what}: {r:?}");
                    let got = scx_mass::volume(
                        &done.body,
                        RelAccuracy::new(1e-11).unwrap(),
                        &mut Scratch::new(),
                        &mut Budget::unlimited(),
                        &stop,
                    )
                    .unwrap()
                    .value;
                    // Each strip under the resolution holds 2.4e-7 mm3 over its length.
                    let want = 20.0 * 3.0 * LENGTH - taken();
                    assert!((got - want).abs() < 1e-5, "{what}: {got}, want {want}");
                    assert_eq!(done.body.faces().count(), 10, "{what}");
                }
                Err(e) => failed.push(format!("{what}: {e:?}")),
            }
        }
    }
}
