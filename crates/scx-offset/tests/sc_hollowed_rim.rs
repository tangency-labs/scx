// Written for solidcorex. Apache-2.0.
//! SolidCraft's chamfer of a hollowed plate's outer rim (row `PF3018`, batch B4; SolidCraft
//! `crates/kernel-solidcore/src/blend_smlib.rs::a_chamfer_picks_the_rim_it_is_given_not_a_cavity_rim_the_mesh_chord_lies_nearer`
//! at 3ca17ff6e4), its volume by hand from the outline's area and length. The plate is
//! `cavity_rim_chamfer.rs`'s (PF2318), whose test bounds the chamfer by its rim's length.

#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    missing_docs
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, Entity};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::Join;
use scx_planar::spline::{Closure, fit_beziers};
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

/// Five-point Gauss-Legendre nodes on [-1, 1].
const X: [f64; 5] = [
    0.0,
    -0.538_469_310_105_683_1,
    0.538_469_310_105_683_1,
    -0.906_179_845_938_664,
    0.906_179_845_938_664,
];

/// Their weights.
const W: [f64; 5] = [
    0.568_888_888_888_888_9,
    0.478_628_670_499_366_5,
    0.478_628_670_499_366_5,
    0.236_926_885_056_189_1,
    0.236_926_885_056_189_1,
];

/// The plate of #24999 in z 0..1, 1000 x 200: its outline the closed fit spline through 8
/// points, one wall; and the outline's area and length. Area by Green's theorem over the cubic
/// pieces (a polynomial of degree 5 that 5-point Gauss-Legendre integrates exactly), length
/// the integral of the speed by the same rule on 200 steps of each piece.
fn plate() -> (Brep, f64, f64) {
    let fit = [
        (500.0, 0.0),
        (379.0, 75.7),
        (0.0, 90.0),
        (-379.0, 75.7),
        (-500.0, 0.0),
        (-329.0, -65.7),
        (0.0, -110.0),
        (329.0, -65.7),
        (500.0, 0.0),
    ]
    .map(|(x, y)| Point2::new(x, y));
    let pieces = fit_beziers(&fit, Closure::Closed).unwrap();
    let (mut area, mut length) = (0.0, 0.0);
    for [p0, p1, p2, p3] in &pieces {
        for i in 0..200 {
            let (a, b) = (f64::from(i) / 200.0, f64::from(i + 1) / 200.0);
            for (x, w) in X.iter().zip(W) {
                let t = 0.5 * (a + b) + 0.5 * (b - a) * x;
                let u = 1.0 - t;
                let at = |c: fn(&Point2) -> f64| {
                    c(p0) * u * u * u
                        + c(p1) * 3.0 * u * u * t
                        + c(p2) * 3.0 * u * t * t
                        + c(p3) * t * t * t
                };
                let rate = |c: fn(&Point2) -> f64| {
                    3.0 * (u * u * (c(p1) - c(p0))
                        + 2.0 * u * t * (c(p2) - c(p1))
                        + t * t * (c(p3) - c(p2)))
                };
                let (dx, dy) = (rate(|v| v.x), rate(|v| v.y));
                let weight = 0.5 * (b - a) * w;
                length += weight * (dx * dx + dy * dy).sqrt();
                area += weight * 0.5 * (at(|v| v.x) * dy - at(|v| v.y) * dx);
            }
        }
    }
    let segs: Vec<Segment> = pieces
        .iter()
        .map(|b| Segment::cubic(b[0], b[1], b[2], b[3]))
        .collect();
    let joins = vec![vec![true; segs.len()]];
    let doc = Document::default();
    let r = Region::new(segs, vec![], doc.resolution()).unwrap();
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let body = with_cx(|cx| {
        scx_make::extrude_joined(
            &r,
            &joins,
            &f,
            Span::new(Length::from_mm(0.0), Length::from_mm(1.0)),
            cx,
        )
    })
    .unwrap()
    .body;
    (body, area, length)
}

/// The distance from `q` to edge `e`.
fn distance(b: &Brep, e: EdgeId, q: Point3) -> f64 {
    scx_bodyq::closest_to_point(b, &[], &[e], q, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap()
        .distance
        .mm()
}

/// SolidCraft `blend_smlib.rs::a_chamfer_picks_the_rim_it_is_given_not_a_cavity_rim_the_mesh_chord_lies_nearer`
/// (#24999): the top outer rim of the plate hollowed to a 0.24 wall, chamfered 0.2. The rim's
/// point (0, -110, 1) is on the rim, every other edge at least the wall away. By hand from the
/// outline's area A and length L (A = 160562.2438, L = 2104.5501): the cavity is the outline
/// offset 0.24 inward, `A - 0.24 L + π 0.24²`, over `1 - 2 (0.24)`; the chamfer takes a
/// triangle of legs 0.2, area 0.02, its centroid 0.2/3 in from the outline, so by Pappus
/// `0.02 (L - 2π 0.2/3)`.
#[test]
fn a_chamfer_picks_the_rim_it_is_given_not_a_cavity_rim_the_mesh_chord_lies_nearer() {
    let (plate, area, length) = plate();
    assert!(
        (area - 160_562.243_8).abs() < 5e-5 && (length - 2_104.550_1).abs() < 5e-5,
        "A {area}, L {length}"
    );
    let wall = 0.24;
    let body =
        with_cx(|cx| scx_offset::shell(&plate, &[], Length::from_mm(-wall), Join::Extend, cx))
            .unwrap()
            .body;
    let q = Point3::new(0.0, -110.0, 1.0);
    let edges: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
    let near = scx_bodyq::closest_to_point(
        &body,
        &[],
        &edges,
        q,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    let Entity::Edge(rim) = near.member else {
        panic!("{near:?}")
    };
    assert!(
        near.distance.mm() < 1e-9,
        "the point is {} off its edge",
        near.distance.mm()
    );
    for &other in edges.iter().filter(|&&e| e != rim) {
        let d = distance(&body, other, q);
        assert!(d > 0.3, "edge {other:?} is {d} from the rim's point");
    }
    let hollowed = area - (area - wall * length + PI * wall * wall) * (1.0 - 2.0 * wall);
    assert!(
        (vol(&body) - hollowed).abs() < 1e-7 * hollowed,
        "{} against {hollowed}",
        vol(&body)
    );
    let want = hollowed - 0.02 * (length - 2.0 * PI * 0.2 / 3.0);
    let ask = BlendAsk {
        edges: vec![rim],
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(0.2))),
        section: Section::Chord,
    };
    let out = with_cx(|cx| blend(&body, &[ask], cx)).unwrap().done.body;
    let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert!(found.is_clean() && found.class == Class::Solid, "{found:?}");
    assert!(
        (vol(&out) - want).abs() < 1e-7 * want,
        "{} against {want}",
        vol(&out)
    );
}
