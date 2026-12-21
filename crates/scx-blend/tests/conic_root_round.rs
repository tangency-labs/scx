// Written for solidcorex. Apache-2.0.
//! Root rounds beside parabola walls (SolidCraft #33787, #7794; repin-c22): a 60 x 60 x 4
//! plate with an upright 6 high joined on its top, a wall of the upright a net (a parabola
//! drawn as a conic of weight 1), and a root edge rounded 2. Each body passes the full check as
//! one shell of one solid, and the volume is the closed form or the bound SolidCraft's tests
//! give.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{PI, SQRT_2};

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(q(a[0], a[1]), q(b[0], b[1]))
}

/// A parabola (SolidCraft's conic of rho 1/2) from `a` to `b` whose tangents meet at `apex`.
fn parabola(a: [f64; 2], apex: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::conic(q(a[0], a[1]), q(apex[0], apex[1]), q(b[0], b[1]), 1.0).unwrap()
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn extrude(segs: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    with_cx(|cx| {
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        scx_make::extrude(
            &region,
            &Frame::WORLD,
            Span::new(Length::from_mm(z0), Length::from_mm(z1)),
            cx,
        )
        .unwrap()
        .body
    })
}

/// The 60 x 60 x 4 plate below `z = 0` with the outline `upright` joined on it, 6 high.
fn on_the_plate(upright: Vec<Segment>) -> Brep {
    let plate = extrude(
        vec![
            line([-30.0, -30.0], [30.0, -30.0]),
            line([30.0, -30.0], [30.0, 30.0]),
            line([30.0, 30.0], [-30.0, 30.0]),
            line([-30.0, 30.0], [-30.0, -30.0]),
        ],
        -4.0,
        0.0,
    );
    joined(&plate, upright, 6.0)
}

/// `body` with the outline `upright` extruded `h` up from `z = 0` joined on.
fn joined(body: &Brep, upright: Vec<Segment>, h: f64) -> Brep {
    let up = extrude(upright, 0.0, h);
    with_cx(|cx| boolean(body, &up, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The edge nearest `at` (SolidCraft's edge pick), by 65 samples along each edge.
fn edge_near(body: &Brep, at: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            for i in 0..=64 {
                let t = interval.min() + interval.length() * f64::from(i) / 64.0;
                let d = (curve.point(t) - at).length();
                if d < best.0 {
                    best = (d, Some(e.id()));
                }
            }
        }
    }
    assert!(best.0 < 0.5, "no edge near {at:?}");
    best.1.unwrap()
}

/// The edge near `at` rounded 2: one shell of one solid that passes the full check, and its
/// volume.
fn rounded(body: &Brep, at: Point3) -> f64 {
    let ask = BlendAsk {
        edges: vec![edge_near(body, at)],
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    };
    let out = with_cx(|cx| blend(body, &[ask], cx)).unwrap().done.body;
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{report:?}"
    );
    let shells: usize = out
        .regions()
        .filter(|r| r.is_solid())
        .map(|r| r.shells().count())
        .sum();
    assert_eq!(shells, 1);
    volume(
        &out,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// SolidCraft's `a_root_round_run_out_beside_a_conic_outline_wall_fills_the_corner_exactly`:
/// the upright's outline a wall from (-10, 0) to (10, 0), a short wall of 1 up to (10, 1) (narrower
/// than the round), a parabola with apex (10, 10) to (0, 10), and walls back round. The root
/// edge along the first wall is rounded 2, wider than the short wall beside the parabola one, so
/// the round runs out past its end. The parabola cuts off 2/3 of its chord-apex triangle (45)
/// and the corner keeps 15: the outline is 185 and the upright 1110. The round adds its
/// section `(1 - pi / 4) r^2 = 4 - pi` along the edge's 20, both ends closed by flat walls.
#[test]
fn a_root_round_run_out_beside_a_conic_outline_wall_fills_the_corner_exactly() {
    let body = on_the_plate(run_out_outline());
    let want = 14400.0 + 6.0 * 185.0 + 20.0 * (4.0 - PI);
    let got = rounded(&body, Point3::new(0.0, 0.0, 0.0));
    assert!((got - want).abs() < 1e-6, "{got} vs {want}");
}

/// SolidCraft's `a_root_round_run_out_with_a_remote_tangent_conic_glyph_fills_the_corner_exactly`:
/// the same, with a glyph of four parabolas joined tangent (between the midpoints of a
/// 20 x 20 square centred on (0, -17), its corners as apexes, area 200 + 4 (100 / 3) = 1000 / 3)
/// extruded 3 on the plate's top away from the round before it is rounded: it adds 1000.
#[test]
fn a_root_round_run_out_with_a_remote_tangent_conic_glyph_fills_the_corner_exactly() {
    let glyph = vec![
        parabola([10.0, -17.0], [10.0, -7.0], [0.0, -7.0]),
        parabola([0.0, -7.0], [-10.0, -7.0], [-10.0, -17.0]),
        parabola([-10.0, -17.0], [-10.0, -27.0], [0.0, -27.0]),
        parabola([0.0, -27.0], [10.0, -27.0], [10.0, -17.0]),
    ];
    let body = joined(&on_the_plate(run_out_outline()), glyph, 3.0);
    let want = 14400.0 + 6.0 * 185.0 + 20.0 * (4.0 - PI) + 1000.0;
    let got = rounded(&body, Point3::new(0.0, 0.0, 0.0));
    assert!((got - want).abs() < 1e-6, "{got} vs {want}");
}

/// The run-out design's upright outline (see above).
fn run_out_outline() -> Vec<Segment> {
    vec![
        line([-10.0, 0.0], [10.0, 0.0]),
        line([10.0, 0.0], [10.0, 1.0]),
        parabola([10.0, 1.0], [10.0, 10.0], [0.0, 10.0]),
        line([0.0, 10.0], [-10.0, 10.0]),
        line([-10.0, 10.0], [-10.0, 0.0]),
    ]
}

/// SolidCraft's `a_root_round_on_one_of_two_conic_walls_is_one_valid_shell`: the lens of two
/// parabolas from (-10, 0) to (10, 0), apexes (0, 10) and (0, -10), area 400 / 3, its upper
/// wall's root rounded 2. A root round only adds material, within the outward parallel strip
/// of width 2 up to height 2: each parabola's speed in x is at most sqrt 2, so the outline is
/// at most 40 sqrt 2 long, and that strip's area is at most `P r + pi r^2` (Steiner).
#[test]
#[ignore = "PF6192: the rib trace at the lens corner beside the other net wall is unresolved (pin #33787)"]
fn a_root_round_on_one_of_two_conic_walls_is_one_valid_shell() {
    let body = on_the_plate(vec![
        parabola([-10.0, 0.0], [0.0, 10.0], [10.0, 0.0]),
        parabola([10.0, 0.0], [0.0, -10.0], [-10.0, 0.0]),
    ]);
    let base = 14400.0 + 6.0 * 400.0 / 3.0;
    let got = rounded(&body, Point3::new(0.0, 5.0, 0.0));
    assert!(
        got > base && got < base + 4.0 * 40.0 * SQRT_2 + 8.0 * PI,
        "{got}"
    );
}
