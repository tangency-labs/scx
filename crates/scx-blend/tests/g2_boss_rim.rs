// Written for solidcorex. Apache-2.0.
//! The pin's `curvature_round_on_a_boss_rim_sums_shared_intervals_once` (#13383,
//! `wr685_gn_equal_area_per_station.rs`): a curvature continuous (G2, equal area) round on
//! a boss's rim, the issue's plate (80 x 50 x 8, an R12 boss 14 tall, R2 on its top edge).
//!
//! Every station of a round on a circular edge has nearly the same thumbweight; the pin
//! widens the area sums' intervals to a grid matched to their width so nearby ones share a
//! sum (`snap_out`, `GnAreaCells::over_held`). scx's `SectionMemo::weight_series` widens to
//! a fixed grid of 2^-36 and keeps each sum by it, so the stations of one run share one.
//! The pin gates its sum count; scx's memo is not counted from outside, so this test keeps
//! the pin's volume truth only.
//!
//! The volume, derived (the pin's): the plate and boss are `32000 + 2016 pi`. In each
//! meridian plane the rim is a right-angle corner between two lines, and the equal-area
//! section takes off the R2 circle's area there by its definition, `A = 4 - pi`, inside
//! the 2 x 2 corner square, whose radii from the boss's axis are 10 to 12. By Pappus the
//! round takes off `2 pi rho A`, `rho` that area's centroid radius, so between `20 pi A`
//! and `24 pi A`. The pin measured 38271.11379759918 (62.34 taken off).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The plate with its boss, and the boss's top rim (radius 12 at height 22).
fn bossed_plate() -> (Brep, EdgeId) {
    let doc = Document::default();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let at = Frame::new(Point3::new(0.0, 0.0, 0.0), up, x).unwrap();
    let plate = made::block(&at, [mm(80.0), mm(50.0), mm(8.0)], &doc)
        .unwrap()
        .body;
    let axis = Frame::new(Point3::new(40.0, 25.0, 8.0), up, x).unwrap();
    let boss = made::cylinder(&axis, mm(12.0), mm(14.0), &doc)
        .unwrap()
        .body;
    let mut plain = PlainCx::new();
    let body = boolean(&plate, &boss, BooleanOp::Union, &mut plain.cx(&doc))
        .unwrap()
        .body;
    let rim: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            (p.z - 22.0).abs() < 1e-9
                && ({
                    let (dx, dy) = (p.x - 40.0, p.y - 25.0);
                    (dx * dx + dy * dy).sqrt() - 12.0
                })
                .abs()
                    < 1e-6
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(rim.len(), 1);
    (body, rim.into_iter().next().unwrap())
}

#[test]
fn a_curvature_round_on_a_boss_rim_takes_off_the_equal_area() {
    let (body, rim) = bossed_plate();
    let doc = Document::default();
    let ask = BlendAsk {
        edges: vec![rim],
        size: Size::Radius(mm(2.0)),
        section: Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::EqualArea,
        },
    };
    let done = blend(&body, &[ask], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body;
    let report = scx_check::check(&done, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    let v = volume(
        &done,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let (whole, area) = (32000.0 + 2016.0 * PI, 4.0 - PI);
    let (least_off, most_off) = (20.0 * PI * area, 24.0 * PI * area);
    assert!(
        v >= whole - most_off && v <= whole - least_off,
        "volume {v}: {} taken off, not in [{least_off}, {most_off}]",
        whole - v
    );
    // the pin's volume, within its integrator's 1e-7 relative
    let pin = 38271.11379759918;
    assert!(
        (v - pin).abs() <= 1e-7 * pin,
        "volume {v} against the pin's {pin}"
    );
}
