// Written for solidcorex. Apache-2.0.
//! SolidCraft's measure tests of PF3018 batch B25 that read volumes after Booleans, restated on
//! scx's Boolean with no app session (here, since scx-boolean's tests cannot make a revolved
//! body):
//!
//! - `curved_internal_void_and_disconnected_material_keep_analytic_volume`
//!   (`crates/kernel-solidcore/src/body_lump_tests.rs`; its STEP round trip is in scx-step's
//!   `sc_b25_step.rs`);
//! - `combine_cut_volume_does_not_depend_on_placement` (`crates/engine/src/measure_centre_tests.rs`).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Span, Turn, extrude, revolve, sphere};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(Point3::from(o), Vec3::from(z), Vec3::from(x)).unwrap()
}

fn polygon(c: &[[f64; 2]]) -> Vec<Segment> {
    (0..c.len())
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % c.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

fn region(outer: Vec<Segment>) -> Region {
    Region::new(outer, Vec::new(), Document::default().resolution()).unwrap()
}

/// `outer` in `f`'s plane extruded from `z0` to `z1`.
fn prism(outer: Vec<Segment>, f: &Frame, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    extrude(
        &region(outer),
        f,
        Span::new(mm(z0), mm(z1)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The box from `lo` to `hi`.
fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let p = |x: f64, y: f64| [x, y];
    let f = frame([0.0, 0.0, lo[2]], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    prism(
        polygon(&[
            p(lo[0], lo[1]),
            p(hi[0], lo[1]),
            p(hi[0], hi[1]),
            p(lo[0], hi[1]),
        ]),
        &f,
        0.0,
        hi[2] - lo[2],
    )
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    boolean(a, b, op, &mut PlainCx::new().cx(&Document::default()))
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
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

fn solids(b: &Brep) -> usize {
    b.lumps().count()
}

/// `b` checks (Full) as solids only, with nothing found, and has `n` lumps.
fn clean(b: &Brep, n: usize, what: &str) {
    let doc = Document::default();
    let r = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(r.class, Class::Solid, "{what}: {r:?}");
    assert!(r.list.is_empty() && r.undecided.is_empty(), "{what}: {r:?}");
    assert_eq!(solids(b), n, "{what}: lumps");
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

fn ball(r: f64) -> Brep {
    let at = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    sphere(&at, mm(r), &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// The lumps of `b` holding `p` in their material.
fn holding(b: &Brep, at: [f64; 3]) -> usize {
    match classify_point(b, Point3::from(at), &mut Budget::unlimited(), &Stop::new()).unwrap() {
        PointClass::In(r) => usize::from(b.lumps().any(|l| l == r)),
        other => panic!("{at:?}: {other:?}"),
    }
}

/// SolidCraft's `curved_internal_void_and_disconnected_material_keep_analytic_volume`: a 40 cube
/// hollowed by a ball of radius 10, a ball of radius 4 joined inside the void (either order,
/// the same volume), then a ball of radius 2 cut from its middle. Two lumps: the shell
/// `4/3 pi (64 - 8)` and the hollow cube `64000 - 4/3 pi 1000` (SolidCraft held 0.2%; here
/// the measure's accuracy). Material at x = 3 and x = 15, none at 0 and 7.
#[test]
fn curved_internal_void_and_disconnected_material_keep_analytic_volume() {
    let hollow = run(
        &cuboid([-20.0; 3], [20.0; 3]),
        &ball(10.0),
        BooleanOp::Subtract,
    );
    let island = ball(4.0);
    let joined = run(&island, &hollow, BooleanOp::Union);
    let reverse = run(&hollow, &island, BooleanOp::Union);
    near(volume(&joined), volume(&reverse), 1e-9, "either order");
    let body = run(&joined, &ball(2.0), BooleanOp::Subtract);
    clean(&body, 2, "nested");
    assert_eq!(solids(&body), 2);
    let want = [
        4.0 / 3.0 * PI * (64.0 - 8.0),
        64_000.0 - 4.0 / 3.0 * PI * 1000.0,
    ];
    let doc = Document::default();
    let mut got: Vec<f64> = body
        .lumps()
        .collect::<Vec<_>>()
        .into_iter()
        .map(|l| volume(&body.part(&[l], &doc).unwrap().0))
        .collect();
    got.sort_by(f64::total_cmp);
    for (g, w) in got.iter().zip(want) {
        near(*g, w, 1e-9, "lump");
    }
    near(volume(&body), want[0] + want[1], 1e-9, "both");
    for (x, n) in [(0.0, 0), (3.0, 1), (7.0, 0), (15.0, 1)] {
        assert_eq!(holding(&body, [x, 0.0, 0.0]), n, "at x = {x}");
    }
}

/// The section of SolidCraft's `cut_ring`, `(radius, height)`: a chamfered 2.1 x 8 bar.
const SECTION: [[f64; 2]; 8] = [
    [16.6, 0.0],
    [17.5, 0.0],
    [18.5, 1.0],
    [18.5, 7.0],
    [17.5, 8.0],
    [16.6, 8.0],
    [16.4, 7.8],
    [16.4, 0.2],
];

/// The section's area and the radius of its centroid (shoelace).
fn section_area_and_centroid() -> (f64, f64) {
    let n = SECTION.len();
    let (mut a, mut cx) = (0.0, 0.0);
    for i in 0..n {
        let ([x0, y0], [x1, y1]) = (SECTION[i], SECTION[(i + 1) % n]);
        let c = x0 * y1 - x1 * y0;
        a += c;
        cx += (x0 + x1) * c;
    }
    (a / 2.0, cx / (3.0 * a))
}

/// SolidCraft's `cut_ring`: [`SECTION`] in the plane through the z axis at 15 degrees from y
/// (toward x), turned 210 degrees about z, less two prisms across its ends and a notch in its top
/// at -x.
fn cut_ring() -> (Brep, Brep) {
    let (s, c) = fmath::sin_cos(15f64.to_radians());
    // x along the radius, y up the axis: the revolve turns about the frame's y axis.
    let at = frame([0.0; 3], [c, -s, 0.0], [s, c, 0.0]);
    let pts: Vec<[f64; 2]> = SECTION.to_vec();
    let region = region(polygon(&pts));
    let turn = Turn::Partial {
        from: 0.0,
        to: 210f64.to_radians(),
    };
    let ring = revolve(
        &region,
        &at,
        turn,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let up = |z: f64| frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let quad = |sy: f64| {
        polygon(&[
            [4.644_832, 15.101_839 * sy],
            [5.173_99, 16.822_301 * sy],
            [4.555_215, 17.000_295 * sy],
            [2.187_187, 15.574_386 * sy],
        ])
    };
    let tools = [
        prism(quad(1.0), &up(-1.0), 0.0, 10.0),
        prism(quad(-1.0), &up(-1.0), 0.0, 10.0),
        prism(
            polygon(&[[-17.6, 0.45], [-19.5, 0.45], [-19.5, -0.45], [-17.6, -0.45]]),
            &up(7.1),
            0.0,
            1.9,
        ),
    ];
    let mut cut = ring.clone();
    for t in &tools {
        cut = run(&cut, t, BooleanOp::Subtract);
    }
    (ring, cut)
}

fn moved(body: &Brep, by: [f64; 3]) -> Brep {
    let doc = Document::default();
    let mut d = body.edit();
    d.transform(&Affine::translation(Vec3::from(by)), &doc)
        .unwrap();
    d.finish(&doc).unwrap().0
}

/// SolidCraft's `combine_cut_volume_does_not_depend_on_placement`: the 210 degree ring is its
/// section's area times the arc its centroid runs (Pappus); less the prisms and the notch it is
/// 993.924 (SolidCraft's fine grid quadrature of each piece, independent of any kernel:
/// 1005.489 - 2 x 5.639 - 0.287), within 2e-4. Moved by up to 10 m in each direction the
/// volume is the same within 1e-6.
#[test]
fn combine_cut_volume_does_not_depend_on_placement() {
    let (ring, here) = cut_ring();
    let (area, r) = section_area_and_centroid();
    near(
        volume(&ring),
        area * r * 210f64.to_radians(),
        1e-9,
        "Pappus",
    );
    clean(&here, 1, "cut ring");
    let v = volume(&here);
    near(v, 993.924, 2e-4, "at the origin");
    for by in [
        [100.0, 0.0, 0.0],
        [900.0, 0.0, 0.0],
        [-1000.0, 100.0, 0.0],
        [0.0, 0.0, 10_000.0],
        [0.0, -10_000.0, 0.0],
    ] {
        let there = volume(&moved(&here, by));
        near(there, v, 1e-6, &format!("moved by {by:?}"));
    }
}
