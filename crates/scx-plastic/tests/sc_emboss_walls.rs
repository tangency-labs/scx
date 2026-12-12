// Written for solidcorex. Apache-2.0.
//! SolidCraft's `cylinder_auto_inference_ignores_remote_finite_tangent_walls_in_each_body_order`
//! (`crates/engine/src/cmd/features_more_tests.rs`, PF3018 batch B7), on [`emboss_cylinder`]
//! with no saved pick: a sleeve (r 10, z 0 to 20) and, 100 up, a stepped post (r 10, z 100
//! to 120, then r 8 to 130), one body of two solids given either way round. The sketch plane
//! y 10 touches both r 10 walls, but the 4 x 5 badge (z 5 to 10) reaches only the sleeve's:
//! the wrap goes there, raised 1, adding the annulus sector r 10 to 11 over 0.4 rad, 5 tall,
//! `0.2 (121 - 100) 5 = 21`; the post is left as it was.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_plastic::emboss::{CylinderEmboss, emboss_cylinder};
use scx_testkit::bodies::made::cylinder;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let settings = Settings::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn post(z0: f64, r: f64, h: f64) -> Brep {
    let f = Frame::new(
        Point3::new(0.0, 0.0, z0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    cylinder(
        &f,
        Length::from_mm(r),
        Length::from_mm(h),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn cylinder_auto_inference_ignores_remote_finite_tangent_walls_in_each_body_order() {
    let sleeve = post(0.0, 10.0, 20.0);
    let remote = union(&post(100.0, 10.0, 20.0), &post(120.0, 8.0, 10.0));
    let p = |x: f64, y: f64| Point2::new(x, y);
    let badge = Region::new(
        vec![
            Segment::line(p(-2.0, 5.0), p(2.0, 5.0)),
            Segment::line(p(2.0, 5.0), p(2.0, 10.0)),
            Segment::line(p(2.0, 10.0), p(-2.0, 10.0)),
            Segment::line(p(-2.0, 10.0), p(-2.0, 5.0)),
        ],
        vec![],
        Document::default().resolution(),
    )
    .unwrap();
    let regions = [badge];
    // x along -x, y along +z: the normal is +y, away from the axis.
    let plane = Frame::new(
        Point3::new(0.0, 10.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
    )
    .unwrap();
    for remote_first in [false, true] {
        let body = if remote_first {
            union(&remote, &sleeve)
        } else {
            union(&sleeve, &remote)
        };
        let e = CylinderEmboss {
            regions: &regions,
            plane,
            at: None,
            depth: 1.0,
        };
        let out = with_cx(|cx| emboss_cylinder(&body, &e, cx))
            .unwrap_or_else(|e| panic!("remote first {remote_first}: {e:?}"));
        let out = out.body.body();
        let added = volume(out) - volume(&body);
        assert!(
            (added - 21.0).abs() <= 21.0 * 1e-9,
            "remote first {remote_first}: {added}"
        );
        // The post is untouched: what lies above z 50 is as it was.
        let above = |b: &Brep| {
            let cut = with_cx(|cx| boolean(b, &post(50.0, 30.0, 100.0), BooleanOp::Intersect, cx))
                .unwrap()
                .body;
            volume(&cut)
        };
        assert!(
            (above(out) - volume(&remote)).abs() <= 1e-9 * volume(&remote),
            "remote first {remote_first}"
        );
    }
}
