// Written for solidcorex. Apache-2.0.
//! SolidCraft's blends on lofted and fitted shapes and the faces they report (row PF3018),
//! as scx library tests: a round and a chamfer on the end circle of a bent lofted tube
//! (`crates/engine/src/tests/curved_seam_round.rs`), a box corner's rounds and a square to
//! circle loft read face by face (`schema/inspect_tests.rs`), and a rounded fit-spline
//! extrusion moved far from the origin (`cmd/solid_move_copy_tests.rs`). Each test names its
//! SolidCraft test.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_brep::{Brep, Document, EdgeShape};
use scx_make::Span;
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Segment, Sense};
use scx_surface::Surface;

use crate::sc::{
    area, block, chain, chamfer, edges_at, frame, p2, rect, rel, round, round_chain, sound, vol,
    with_cx,
};

/// Radius of the tube, radius of the bend of its axis, and the turn (radians).
const TUBE: f64 = 20.0;
const BEND: f64 = 100.0;
const TURN: f64 = PI / 3.0;

/// Five circles of the tube's radius, square to an arc of radius `BEND` that turns `TURN`
/// from the origin (the axis leaves along +x, the arc's centre at (0, BEND)), lofted into one
/// body (SolidCraft's `bent_tube`; its sketch planes' x is +z, y `(sin t, -cos t, 0)`).
fn bent_tube() -> Brep {
    let sections: Vec<Section> = (0..5)
        .map(|i| {
            let t = TURN * f64::from(i) / 4.0;
            let (s, c) = (fmath::sin(t), fmath::cos(t));
            let f = frame(
                [BEND * s, BEND * (1.0 - c), 0.0],
                [c, s, 0.0],
                [0.0, 0.0, 1.0],
            );
            Section::new(f, vec![Segment::circle(p2(0.0, 0.0), TUBE, Sense::Forward)])
        })
        .collect();
    with_cx(|cx| {
        loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
            .unwrap()
            .body
    })
}

/// A point of the start circle 45 degrees round from the arc's plane (away from the seams'
/// ends).
fn start_circle() -> [f64; 3] {
    let a = PI / 4.0;
    [0.0, -TUBE * fmath::cos(a), TUBE * fmath::sin(a)]
}

/// The distance from the bend's core circle.
fn core(p: Point3) -> f64 {
    fmath::hypot(fmath::hypot(p.x, p.y - BEND) - BEND, p.z)
}

/// `curved_seam_round.rs::a_round_on_the_end_circle_of_a_bent_lofted_tube_is_a_rolling_ball_blend`:
/// the loft is the bent tube (`pi r^2` times the axis length); a 3 mm round on its start circle
/// takes off about what it takes off a straight tube (Pappus, the corner `9 (1 - pi/4)` at
/// `0.2234 * 3` inside the wall), within 8%. SolidCraft's mesh check of the ball is read here
/// on the round's edges: every point of an edge on the round (off the end plane, within the
/// ball's reach) is 3 from the curve of the ball's centres.
#[test]
fn a_round_on_the_end_circle_of_a_bent_lofted_tube_is_a_rolling_ball_blend() {
    let b = bent_tube();
    let before = vol(&b);
    assert!(
        rel(before, PI * TUBE * TUBE * BEND * TURN) < 1e-3,
        "{before}"
    );
    let out = round_chain(&b, &[start_circle()], 3.0).unwrap_or_else(|e| panic!("{e:?}"));
    sound("round", &out);
    let straight = 2.0 * PI * 9.0 * (1.0 - PI / 4.0) * (TUBE - 0.2234 * 3.0);
    let removed = before - vol(&out);
    assert!(
        (removed - straight).abs() < 0.08 * straight,
        "removed {removed}, a straight tube loses {straight}"
    );
    let round_r = 3.0;
    let centres: Vec<Point3> = (0..720)
        .map(|i| {
            let a = 2.0 * PI * f64::from(i) / 720.0;
            let rho = BEND + (TUBE - round_r) * fmath::cos(a);
            Point3::new(
                round_r,
                BEND - (rho * rho - round_r * round_r).sqrt(),
                (TUBE - round_r) * fmath::sin(a),
            )
        })
        .collect();
    let (mut count, mut worst) = (0, 0.0_f64);
    for e in out.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        for i in 0..=64 {
            let p = curve.point(interval.min() + interval.length() * f64::from(i) / 64.0);
            if p.x > 1e-3
                && p.x < round_r + 0.5
                && core(p) < TUBE - 0.02
                && core(p) > TUBE - round_r - 0.5
            {
                let d = centres
                    .iter()
                    .map(|c| (*c - p).length())
                    .fold(f64::INFINITY, f64::min);
                count += 1;
                worst = worst.max((d - round_r).abs());
            }
        }
    }
    assert!(count > 0, "no edge on the round");
    assert!(
        worst < 0.02,
        "the round's edges are {worst} mm off the ball's"
    );
}

/// `curved_seam_round.rs::a_chamfer_on_the_end_circle_of_a_bent_lofted_tube_builds`: a 3 mm
/// chamfer there takes off about what a straight tube loses (a triangle of 4.5 mm2 a third of
/// 3 mm inside the wall), within 8%.
#[test]
fn a_chamfer_on_the_end_circle_of_a_bent_lofted_tube_builds() {
    let b = bent_tube();
    let before = vol(&b);
    let picks = edges_at(&b, &[start_circle()]);
    let out = chamfer(&b, &chain(&b, &picks), 3.0).unwrap_or_else(|e| panic!("{e:?}"));
    sound("chamfer", &out);
    let straight = 2.0 * PI * 4.5 * (TUBE - 1.0);
    let removed = before - vol(&out);
    assert!(
        (removed - straight).abs() < 0.08 * straight,
        "removed {removed}, a straight tube loses {straight}"
    );
}

fn kinds(b: &Brep) -> [usize; 4] {
    let mut k = [0; 4];
    for f in b.faces() {
        k[match f.surface() {
            Surface::Plane(_) => 0,
            Surface::Cylinder(_) => 1,
            Surface::Sphere(_) => 2,
            _ => 3,
        }] += 1;
    }
    k
}

/// `inspect_tests.rs::model_faces_report_rounds_corner_patches_and_spline_faces` (#24340): a
/// 20 mm box's corner rounded R2 on its three edges has six planes, three cylinders of radius
/// 2 and a sphere patch of radius 2 centred at (18, 18, 18), an eighth of the sphere (area
/// `2 pi`). A loft from a 20 mm square to a circle of radius 6 15 above has two plane ends and
/// four freeform sides. (The listing's JSON is the app's.)
#[test]
fn model_faces_report_rounds_corner_patches_and_spline_faces() {
    let b = block([0.0; 3], [20.0; 3]);
    let edges = edges_at(
        &b,
        &[[20.0, 20.0, 10.0], [20.0, 10.0, 20.0], [10.0, 20.0, 20.0]],
    );
    let r = round(&b, &edges, 2.0).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(kinds(&r), [6, 3, 1, 0]);
    for f in r.faces() {
        match f.surface() {
            Surface::Cylinder(c) => assert!((c.radius().mm() - 2.0).abs() < 1e-9),
            Surface::Sphere(s) => {
                assert!((s.radius().mm() - 2.0).abs() < 1e-9);
                assert!((s.frame().origin() - Point3::new(18.0, 18.0, 18.0)).length() < 1e-9);
                let a = crate::sc::face_area(f);
                assert!((a - 2.0 * PI).abs() < 1e-6, "{a}");
            }
            _ => {}
        }
    }
    let square = Section::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        rect([90.0, -10.0], [110.0, 10.0]),
    );
    let circle = Section::new(
        frame([0.0, 0.0, 15.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        vec![Segment::circle(p2(100.0, 0.0), 6.0, Sense::Forward)],
    );
    let t = with_cx(|cx| {
        loft(&[square, circle], &Loft::new(LoftRules::as_saved()), cx)
            .unwrap()
            .body
    });
    sound("loft", &t);
    assert_eq!(kinds(&t), [2, 0, 0, 4]);
}

/// `b` moved by `a`.
fn moved(b: &Brep, a: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(a, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// `solid_move_copy_tests.rs::filleted_spline_extrusion_moved_far_from_origin_still_measures`
/// (#29322): a closed fit spline through eight points extruded 2, its top edge rounded 0.17
/// (the tangent chain), moved 9000 to 10000 mm (and turned 37 degrees about (1, 2, 3)): it
/// stays sound, has 4 faces and 5 edges (the wall one spline), and its volume and area are
/// the unmoved body's.
#[test]
fn filleted_spline_extrusion_moved_far_from_origin_still_measures() {
    let pts = [
        [2.0, 0.0],
        [1.51, 1.14],
        [0.0, 1.35],
        [-1.51, 1.14],
        [-2.0, 0.0],
        [-1.31, -0.986],
        [0.0, -1.65],
        [1.31, -0.986],
        [2.0, 0.0],
    ]
    .map(|[x, y]| p2(x, y));
    let spans = fit_beziers(&pts, Closure::Closed).unwrap();
    let outline: Vec<Segment> = spans
        .iter()
        .map(|s| Segment::cubic(s[0], s[1], s[2], s[3]))
        .collect();
    // one curve all round: its pieces make one wall, as SolidCraft's spline does
    let joins = vec![(0..outline.len()).map(|i| i > 0).collect::<Vec<_>>()];
    let part = with_cx(|cx| {
        let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(2.0));
        scx_make::extrude_joined(&region, &joins, &f, span, cx)
            .unwrap()
            .body
    });
    let base = round_chain(&part, &[[0.0, -1.65, 2.0]], 0.17).unwrap_or_else(|e| panic!("{e:?}"));
    sound("unmoved", &base);
    let counts = |b: &Brep| (b.faces().count(), b.edges().count());
    let (v0, a0, n0) = (vol(&base), area(&base), counts(&base));
    assert_eq!(n0, (4, 5));
    let turn =
        Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 37f64.to_radians()).unwrap();
    let cases = [
        Affine::translation(Vec3::new(9000.0, 0.0, 0.0)),
        Affine::translation(Vec3::new(10000.0, 0.0, 0.0)),
        Affine::translation(Vec3::new(-10000.0, 0.0, 0.0)),
        Affine::translation(Vec3::new(0.0, 10000.0, 0.0)),
        Affine::translation(Vec3::new(10000.0, -5000.0, 3000.0)) * turn,
    ];
    for (k, a) in cases.iter().enumerate() {
        let m = moved(&base, a);
        sound(&format!("move {k}"), &m);
        assert_eq!(counts(&m), n0, "move {k}");
        assert!(
            (vol(&m) - v0).abs() < 1e-5,
            "move {k}: volume {} != {v0}",
            vol(&m)
        );
        assert!(
            (area(&m) - a0).abs() < 1e-5,
            "move {k}: area {} != {a0}",
            area(&m)
        );
    }
}
