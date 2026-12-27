// Written for solidcorex. Apache-2.0.
//! A cylinder protruding from a block leaves a circular segment at its lower end.
//! Rounding both the chord and the arc leaves two corner patches collapsed at
//! the ends of the torus. The supports meet past the trim at those poles.

#![allow(clippy::unwrap_used)]

use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Document, Edge, EdgeShape};
use scx_check::{Class, Scope};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn segment(radius: f64) -> (scx_check::Findings, u64) {
    rounded(radius, 7., -11., 3., Affine::IDENTITY, false)
}

fn rounded(
    radius: f64,
    r: f64,
    x: f64,
    y: f64,
    pose: Affine,
    corner: bool,
) -> (scx_check::Findings, u64) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let at = |x, y, z| {
        Frame::new(
            pose.apply(Point3::new(x, y, z)),
            pose.apply_vec(Vec3::Z),
            pose.apply_vec(Vec3::X),
        )
        .unwrap()
    };
    let mm = Length::from_mm;
    let block = scx_make::block(&at(-10., -12., -9.), [mm(20.), mm(24.), mm(18.)], cx)
        .unwrap()
        .body;
    let boss = scx_make::cylinder(&at(x, y, -1.5), mm(r), mm(13.), cx)
        .unwrap()
        .body;
    let stock = boolean(&block, &boss, BooleanOp::Union, cx).unwrap().body;
    let axis = pose.apply_vec(Vec3::Z);
    let centre = pose.apply(Point3::new(x, y, -1.5));
    let on_end = |p: Point3| (p - centre).dot(axis).abs() < 1e-9;
    let mut rim: Vec<_> = stock
        .edges()
        .filter(|e| on_end(e.start().point()) && on_end(e.end().point()))
        .collect();
    if corner {
        assert_eq!(rim.len(), 3);
        // Keep the arc and the longer chord, in that order.
        let key = |e: Edge<'_>| {
            if matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(_),
                    ..
                }
            ) {
                f64::INFINITY
            } else {
                e.start().point().distance(e.end().point())
            }
        };
        rim.sort_by(|a, b| key(*b).total_cmp(&key(*a)));
        assert!(
            matches!(rim.as_slice(), [arc,long,short] if key(*arc).is_infinite() && key(*long).is_finite() && key(*long)>key(*short))
        );
        rim.truncate(2);
    }
    assert_eq!(rim.len(), 2);
    let edges = rim.into_iter().map(Edge::id).collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(radius)),
        section: Section::Circle,
    };
    let options = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    let body = blend_with(&stock, &[ask], &options, cx).unwrap().done.body;
    assert_eq!(body.faces().len(), if corner { 12 } else { 13 });
    let mut check = PlainCx::new();
    let report = scx_check::check(&body, &mut check.cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid);
    (report, check.charged())
}

#[test]
fn the_chord_and_arc_of_a_segment_round_together() {
    for radius in [0.15, 0.30] {
        let (report, _) = segment(radius);
        assert!(report.is_clean(), "{radius}: {report:?}");
    }
}

#[test]
fn a_long_run_is_settled_within_the_original_cell_cap() {
    let (report, work) = segment(0.4);
    assert!(report.is_clean(), "{report:?}");
    // About 294k units instead of 498k for the full check alone.
    assert!(work < 400_000, "{work}");
}

#[test]
fn the_arc_and_longer_chord_at_a_block_corner_stay_clean() {
    // Pose the tools before the union. Moving the finished stock changes
    // the trims read by the full check at the tilted corner.
    for (radius, r, coord, angle, shift) in [
        (0.39, 5.5, -11.5, 0., Vec3::new(100., -37., 70.)),
        (0.42, 5.5, -11.5, 0., Vec3::new(300., -111., 210.)),
        (0.42, 6., -11., 0.03, Vec3::new(100., -37., 70.)),
    ] {
        let pose =
            Affine::translation(shift) * Affine::rotation(Point3::ORIGIN, Vec3::Y, angle).unwrap();
        let (report, _) = rounded(radius, r, coord, coord, pose, true);
        assert!(report.is_clean(), "{radius} {angle}: {report:?}");
    }
}
