// Written for solidcorex. Apache-2.0.
//! Row PF2687: SolidCraft's pot with a swept handle (its
//! `a_revolved_arc_split_by_a_handle_path_keeps_one_face_and_takes_its_round`), the handle's
//! junction with the pot rounded R15. The Boolean cuts the junction's intersection curve at
//! the sphere's seam with a knot there and ends the edges one rounding (`3.6e-15`) past it;
//! the round's net, sampled across the seam, cut its spans at both, and the rails' last span
//! was a sliver the curve check fails (`CurveShape` `InnerPoles` at `t = 30.44`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Path, PathFrame, Piece, RevolveOptions, Shape, Turn, revolve_with, sweep};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edge nearest `at`, as SolidCraft picks one.
fn nearest_edge(b: &Brep, at: Point3) -> EdgeId {
    let mut best = (f64::MAX, None);
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let d = (0..=4096)
            .map(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 4096.0;
                (curve.point(t) - at).length()
            })
            .fold(f64::MAX, f64::min);
        if d < best.0 {
            best = (d, Some(e.id()));
        }
    }
    best.1.unwrap()
}

/// The pot: the R100 ball about (0, 0, 75) less its cap below z = 0, revolved about Z from
/// its profile in the XZ plane (so its seam lies at +X, y = 0).
fn pot() -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let base = 66.143_782_776_614_77;
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(base, 0.0)),
        Segment::arc(p(0.0, 75.0), p(base, 0.0), p(0.0, 175.0), Sense::Forward),
        Segment::line(p(0.0, 175.0), p(0.0, 0.0)),
    ];
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    revolve_with(
        &region,
        &frame,
        Turn::Full,
        RevolveOptions::default(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The handle: an r 17.5 circle (its seam at -Y) swept from (0, 0, 250) along +X 40, a
/// clockwise 112.5 degree arc of r 60 about (40, 0, 190), and the leg down into the pot.
fn handle() -> Brep {
    let doc = Document::default();
    let region = Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), 17.5, Sense::Forward)],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap();
    let plane = Frame::new(
        Point3::new(0.0, 0.0, 250.0),
        Vec3::X,
        Vec3::new(0.0, -1.0, 0.0),
    )
    .unwrap();
    let bend_end = Point3::new(95.432_771_950_677_2, 0.0, 167.038_994_058_094_6);
    let pieces = [
        Piece::Line {
            from: Point3::new(0.0, 0.0, 250.0),
            to: Point3::new(40.0, 0.0, 250.0),
        },
        Piece::Arc {
            centre: Point3::new(40.0, 0.0, 190.0),
            axis: UnitVec3::Y,
            start: Point3::new(40.0, 0.0, 250.0),
            angle: 112.5_f64.to_radians(),
        },
        Piece::Line {
            from: bend_end,
            to: Point3::new(57.308_972_344_637_716, 0.0, 75.0),
        },
    ];
    let path = Path::new(&pieces, doc.resolution()).unwrap();
    sweep(
        &region,
        &plane,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The junction rounds R15 into a body that passes the full check, adding material.
#[test]
fn a_handle_junction_cut_at_the_pots_seam_rounds_clean() {
    let pot = pot();
    // the ball less its cap of height 25: 4/3 pi 100^3 - pi 25^2 (100 - 25/3)
    let ball = 4.0 / 3.0 * PI * 1.0e6 - PI * 625.0 * (100.0 - 25.0 / 3.0);
    assert!((vol(&pot) - ball).abs() < 1e-6 * ball, "{}", vol(&pot));
    let joined = with_cx(|cx| boolean(&pot, &handle(), BooleanOp::Union, cx).unwrap().body);
    let before = vol(&joined);
    let junction = nearest_edge(&joined, Point3::new(81.4, 17.5, 133.1));
    let made = with_cx(|cx| {
        let asks = [BlendAsk {
            edges: vec![junction],
            size: Size::Radius(Length::from_mm(15.0)),
            section: Section::Circle,
        }];
        blend_with(&joined, &asks, &BlendOptions::default(), cx)
            .unwrap()
            .done
            .body
    });
    let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid);
    assert!(report.list.is_empty(), "{:?}", report.list);
    let after = vol(&made);
    assert!(
        after > before,
        "the concave junction round adds material: {after} vs {before}"
    );
    // the pin's answer, SolidCraft's own test run on it: 4201542.964612473 (joined
    // 4197016.198073505)
    let pin = 4_201_542.964_612_473;
    assert!(
        (after - pin).abs() < 1e-8 * pin,
        "{after} vs the pin's {pin}"
    );
}
