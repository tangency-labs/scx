// Written for solidcorex. Apache-2.0.
//! SolidCraft's perforated sheet (`crates/engine/src/cmd/sheet_tests.rs::perforated_sheet_takes_a_thousand_round_holes`,
//! #732, row PF3018) as an scx library test: a 400 x 470 x 0.8 sheet with a thousand 1 mm
//! holes on a 1.5 mm 60 degree staggered grid. SolidCraft cuts them in two sketches of 500
//! through its sheet-metal flat (its budget refused the second); here the sheet's region
//! carries all thousand holes, extruded once, and takes off exactly their cylinders.

#![allow(clippy::unwrap_used, clippy::cast_precision_loss)]

use core::f64::consts::PI;

use scx_brep::Document;
use scx_brep::op::{PlainCx, Scratch};
use scx_check::{Class, Scope, check};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};

#[test]
fn perforated_sheet_takes_a_thousand_round_holes() {
    let (p, dy) = (1.5_f64, 1.5_f64 * 3f64.sqrt() / 2.0);
    let mut holes = Vec::new();
    'grid: for r in 0..(450.0 / dy) as usize {
        for k in 0..(380.0 / p) as usize {
            let x = 10.0 + k as f64 * p + if r % 2 == 1 { p / 2.0 } else { 0.0 };
            holes.push(vec![Segment::circle(
                Point2::new(x, 10.0 + r as f64 * dy),
                0.5,
                Sense::Reversed,
            )]);
            if holes.len() == 1000 {
                break 'grid;
            }
        }
    }
    let c =
        [[0.0, 0.0], [400.0, 0.0], [400.0, 470.0], [0.0, 470.0]].map(|[x, y]| Point2::new(x, y));
    let outer = (0..4)
        .map(|i| Segment::line(c[i % 4], c[(i + 1) % 4]))
        .collect();
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&doc);
    let region = Region::new(outer, holes, doc.resolution()).unwrap();
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(0.8));
    let sheet = extrude(&region, &f, span, &mut cx).unwrap().body;
    let v = volume(
        &sheet,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let want = 400.0 * 470.0 * 0.8 - 1000.0 * PI * 0.25 * 0.8;
    assert!((v - want).abs() < 1e-9 * want, "{v} vs {want}");
    let found = check(&sheet, &mut cx, Scope::Full).unwrap();
    assert!(found.is_clean() && found.class == Class::Solid, "{found:?}");
}
