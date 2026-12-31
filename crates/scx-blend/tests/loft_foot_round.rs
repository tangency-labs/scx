// Written for solidcorex. Apache-2.0.
//! Row PF2589: a radius-1 round of the foot where a cylinder meets a
//! six-section lofted wall, the case built from the pin's own test commands
//! (`rounded_loft_face`): six closed fit splines through 12 points each, lofted with joins
//! (one wall face), a cylinder r 6 h 14 at (0, 0, 25) joined on, the closed foot edge
//! rounded, the spine's turns mitred first as SolidCraft asks.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::blend::Section as Profile;

type Q = [f64; 2];

const SECTIONS: [(f64, [Q; 12]); 6] = [
    (
        -50.0,
        [
            [2.070552, 15.170371],
            [5.656854, 16.464466],
            [7.727407, 18.705905],
            [7.727407, 21.294095],
            [5.656854, 23.535534],
            [2.070552, 24.829629],
            [-2.070552, 24.829629],
            [-5.656854, 23.535534],
            [-7.727407, 21.294095],
            [-7.727407, 18.705905],
            [-5.656854, 16.464466],
            [-2.070552, 15.170371],
        ],
    ),
    (
        -30.0,
        [
            [4.753197, 10.144903],
            [13.641449, 12.421417],
            [17.739175, 17.359335],
            [17.739175, 22.640665],
            [13.641449, 27.578583],
            [4.753197, 29.855097],
            [-4.753197, 29.855097],
            [-13.641449, 27.578583],
            [-17.739175, 22.640665],
            [-17.739175, 17.359335],
            [-13.641449, 12.421417],
            [-4.753197, 10.144903],
        ],
    ),
    (
        -10.0,
        [
            [6.390064, 6.088642],
            [19.048813, 8.888193],
            [23.848042, 16.272463],
            [23.848042, 23.727537],
            [19.048813, 31.111807],
            [6.390064, 33.911358],
            [-6.390064, 33.911358],
            [-19.048813, 31.111807],
            [-23.848042, 23.727537],
            [-23.848042, 16.272463],
            [-19.048813, 8.888193],
            [-6.390064, 6.088642],
        ],
    ),
    (
        10.0,
        [
            [6.537189, 5.361726],
            [18.243501, 9.053899],
            [24.397123, 16.077686],
            [24.397123, 23.922314],
            [18.243501, 30.946101],
            [6.537189, 34.638274],
            [-6.537189, 34.638274],
            [-18.243501, 30.946101],
            [-24.397123, 23.922314],
            [-24.397123, 16.077686],
            [-18.243501, 9.053899],
            [-6.537189, 5.361726],
        ],
    ),
    (
        30.0,
        [
            [5.311867, 9.096713],
            [15.614184, 11.412199],
            [19.824158, 17.078473],
            [19.824158, 22.921527],
            [15.614184, 28.587801],
            [5.311867, 30.903287],
            [-5.311867, 30.903287],
            [-15.614184, 28.587801],
            [-19.824158, 22.921527],
            [-19.824158, 17.078473],
            [-15.614184, 11.412199],
            [-5.311867, 9.096713],
        ],
    ),
    (
        50.0,
        [
            [2.329371, 14.204445],
            [6.363961, 15.757359],
            [8.693332, 18.447086],
            [8.693332, 21.552914],
            [6.363961, 24.242641],
            [2.329371, 25.795555],
            [-2.329371, 25.795555],
            [-6.363961, 24.242641],
            [-8.693332, 21.552914],
            [-8.693332, 18.447086],
            [-6.363961, 15.757359],
            [-2.329371, 14.204445],
        ],
    ),
];

/// The closed C2 cubic through `p` on chord-length parameters, one Bezier per span.
fn periodic_c2(p: &[Q]) -> Vec<Segment> {
    let n = p.len();
    let pt = |i: usize| Point2::new(p[i % n][0], p[i % n][1]);
    let h: Vec<f64> = (0..n).map(|i| (pt(i + 1) - pt(i)).length()).collect();
    // h[i-1] m[i+1] + 2 (h[i-1] + h[i]) m[i] + h[i] m[i-1]
    //   = 3 (h[i]/h[i-1] (p[i]-p[i-1]) + h[i-1]/h[i] (p[i+1]-p[i])), cyclic; Gauss-Seidel.
    let mut m: Vec<[f64; 2]> = vec![[0.0; 2]; n];
    let rhs: Vec<[f64; 2]> = (0..n)
        .map(|i| {
            let (a, b) = (h[(i + n - 1) % n], h[i]);
            let d0 = pt(i) - pt(i + n - 1);
            let d1 = pt(i + 1) - pt(i);
            [
                3.0 * (b / a * d0.x + a / b * d1.x),
                3.0 * (b / a * d0.y + a / b * d1.y),
            ]
        })
        .collect();
    for _ in 0..2000 {
        for i in 0..n {
            let (a, b) = (h[(i + n - 1) % n], h[i]);
            for k in 0..2 {
                m[i][k] = (rhs[i][k] - a * m[(i + 1) % n][k] - b * m[(i + n - 1) % n][k])
                    / (2.0 * (a + b));
            }
        }
    }
    (0..n)
        .map(|i| {
            let j = (i + 1) % n;
            let c1 = Point2::new(
                pt(i).x + h[i] * m[i][0] / 3.0,
                pt(i).y + h[i] * m[i][1] / 3.0,
            );
            let c2 = Point2::new(
                pt(j).x - h[i] * m[j][0] / 3.0,
                pt(j).y - h[i] * m[j][1] / 3.0,
            );
            Segment::cubic(pt(i), c1, c2, pt(j))
        })
        .collect()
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

fn edge_near(body: &Brep, at: Point3) -> EdgeId {
    body.edges()
        .map(|e| {
            let d = match e.shape() {
                EdgeShape::Curve { curve, interval } => (0..=400)
                    .map(|i| {
                        let t = interval.min() + interval.length() * f64::from(i) / 400.0;
                        (curve.point(t) - at).length()
                    })
                    .fold(f64::INFINITY, f64::min),
                EdgeShape::Collapsed => f64::INFINITY,
            };
            (d, e.id())
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// Truth: the round adds faces and material (the foot is concave), and the result checks
/// clean at `Scope::Full`. The wall's knots sit in clusters 1e-5 apart among intervals of
/// 0.1; the foot crosses a cluster and crosses it back near the closing vertex.
#[test]
fn a_cylinder_foot_round_on_a_six_section_loft_builds() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let sections: Vec<Section> = SECTIONS
        .iter()
        .map(|(x, p)| {
            let frame = Frame::new(Point3::new(*x, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
            let segs = periodic_c2(p);
            let n = segs.len();
            Section::new(frame, segs).with_joins(vec![true; n])
        })
        .collect();
    let lofted = loft(&sections, &Loft::new(LoftRules::as_saved()), &mut cx)
        .unwrap_or_else(|e| panic!("loft: {e}"))
        .body;
    assert_eq!(lofted.faces().count(), 3);
    let frame = Frame::new(Point3::new(0.0, 0.0, 25.0), Vec3::Z, Vec3::X).unwrap();
    let cyl = scx_make::cylinder(&frame, Length::from_mm(6.0), Length::from_mm(14.0), &mut cx)
        .unwrap()
        .body;
    let joined = boolean(&lofted, &cyl, BooleanOp::Union, &mut cx)
        .unwrap_or_else(|e| panic!("union: {e}"))
        .body;
    assert_eq!(joined.faces().count(), 5);
    let before = vol(&joined);
    let edge = edge_near(&joined, Point3::new(-6.0, 0.0, 34.0));
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(1.0)),
        section: Profile::Circle,
    };
    let opts = BlendOptions {
        turn: TurnChoice::MitreFirst,
        ..BlendOptions::default()
    };
    let done = blend_with(&joined, &[ask], &opts, &mut cx).unwrap_or_else(|e| panic!("blend: {e}"));
    let after = done.done.body;
    assert!(after.faces().count() > 5);
    assert!(vol(&after) > before, "{} <= {before}", vol(&after));
    let class = scx_check::check(&after, &mut cx, Scope::Full)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
}
