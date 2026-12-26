// Written for solidcorex. Apache-2.0.
//! A corner of both convexities set back (PF901 group 16). The body is a step, a 30 x 20 x 10
//! box with a 15 x 20 x 10 box on it at `x` in `[0, 15]`; at `V = (15, 0, 10)` two convex edges
//! (along x and up) and the concave one (along y) meet, and the front face has a reflex angle.
//!
//! **Curvature-continuous rounds on all three** (the pin's `cov-fillet-g2-mixed-corner`): the
//! corner is one fill of order 2, its sections at 3 and its six patches between planes. The
//! volume is taken apart from `V`: the three faces there have no flux of `x - V`, the far
//! planes have their heights, a round of length `l` has `2 a l` with `a` the area its section
//! cuts off (the circle's, `4 - pi`), and the fill's is a Gauss quadrature of its six patches.
//!
//! Circles of two sizes on the two convex edges, the concave one sharp, are a turn and
//! mitred (row `PF933`, `unequal_turn.rs`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError, Order2Fill, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const G2: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::EqualArea,
};
const AT: Point3 = Point3::new(15.0, 0.0, 10.0);

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The step: its outline in x and z, extruded along y.
pub(crate) fn step() -> Brep {
    let q = [
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 10.0],
        [15.0, 10.0],
        [15.0, 20.0],
        [0.0, 20.0],
    ]
    .map(|[x, z]| Point2::new(x, z));
    let doc = Document::default();
    let sides = (0..6).map(|i| Segment::line(q[i], q[(i + 1) % 6]));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    // the frame's y is the world's z, its z the world's -y
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let span = Span::new(mm(-20.0), mm(0.0));
    made::extrude(&region, &frame.unwrap(), span, &doc)
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let at = |e: &EdgeId| match body.edge(*e).unwrap().shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - q).length() < 1e-9,
        EdgeShape::Collapsed => false,
    };
    body.edges().map(scx_brep::Edge::id).find(at).unwrap()
}

/// The corner's edges: along x (convex), along y (concave) and up (convex).
fn corner(body: &Brep) -> [EdgeId; 3] {
    [p(22.5, 0.0, 10.0), p(15.0, 10.0, 10.0), p(15.0, 0.0, 15.0)].map(|q| edge_at(body, q))
}

fn ask(edge: EdgeId, r: f64, section: Section) -> BlendAsk {
    BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(r)),
        section,
    }
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    run_with(body, asks, &BlendOptions::default())
}

fn run_with(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, asks, opts, &mut cx)
}

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let mut budget = Budget::unlimited();
    volume(b, accuracy, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// Gauss' rule of eight points on `[0, 1]`.
fn gauss() -> Vec<[f64; 2]> {
    [
        [0.183_434_642_495_649_8, 0.362_683_783_378_362],
        [0.525_532_409_916_329, 0.313_706_645_877_887_3],
        [0.796_666_477_413_626_7, 0.222_381_034_453_374_48],
        [0.960_289_856_497_536_3, 0.101_228_536_290_376_26],
    ]
    .into_iter()
    .flat_map(|[x, w]| [[0.5 - 0.5 * x, 0.5 * w], [0.5 + 0.5 * x, 0.5 * w]])
    .collect()
}

/// The flux of `x - V` out through the fill's patches, each over its whole square in 8 x 8
/// parts. All patches have one orientation, outward at the centre, which is the corner of the
/// last three and where the outward normal is along `out`.
fn fill_flux(b: &Brep, made: &Blended, out: Vec3) -> f64 {
    let jet = |f, u, v| {
        let surface = b.face(f).unwrap().surface();
        let s = surface.jet::<1>(Point2::new(u, v), [Approach::Above; 2]);
        let [x, su, sv] = [[0, 0], [1, 0], [0, 1]].map(|[i, j]| s.get(i, j).unwrap());
        (x - (AT - Point3::ORIGIN), su.cross(sv))
    };
    let faces = made.fills()[0].faces();
    let sign = jet(faces[3], 0.0, 0.0).1.dot(out).signum();
    let (rule, mut flux) = (gauss(), 0.0);
    for &f in faces {
        for (i, j) in (0..64).map(|k| (k / 8, k % 8)) {
            for &[x, wx] in &rule {
                for &[y, wy] in &rule {
                    let uv = [f64::from(i) + x, f64::from(j) + y].map(|t| t / 8.0);
                    let (from, n) = jet(f, uv[0], uv[1]);
                    flux += from.dot(n) * wx * wy / 64.0;
                }
            }
        }
    }
    sign * flux
}

/// The unit normal of `surface` at its point nearest `at`, and its normal curvature there
/// along three directions: `d` and the two at 60 degrees to it, each put in the tangent plane.
/// Three make the curvature of every direction. Both signs are the normal's along `up`.
fn bent(surface: &Surface, at: Point3, d: Vec3, up: Vec3) -> (Vec3, [f64; 3]) {
    let mut budget = Budget::unlimited();
    let foot = surface.invert(at, None, None, &mut budget, &Stop::new());
    let foot = *foot.unwrap().foot();
    assert!(foot.distance < 1e-9, "{}", foot.distance);
    let s = surface.jet::<2>(foot.at, [Approach::Above; 2]);
    let g = |i, j| s.get(i, j).unwrap();
    let (su, sv) = (g(1, 0), g(0, 1));
    let n = su.cross(sv).normalized().unwrap().as_vec();
    let n = n * n.dot(up).signum();
    let (uu, uv, vv) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let det = uu * vv - uv * uv;
    let across = n.cross(d);
    let k = [0.0, 1.0, 2.0].map(|third| {
        let t = third * core::f64::consts::FRAC_PI_3;
        let d = d * scx_num::fmath::cos(t) + across * scx_num::fmath::sin(t);
        let (a, b) = (
            (d.dot(su) * vv - d.dot(sv) * uv) / det,
            (d.dot(sv) * uu - d.dot(su) * uv) / det,
        );
        (g(2, 0) * (a * a) + g(1, 1) * (2.0 * a * b) + g(0, 2) * (b * b)).dot(n)
    });
    (n, k)
}

#[test]
fn curvature_rounds_of_both_convexities_meet_in_one_fill() {
    let body = step();
    let [x, y, z] = corner(&body);
    let asks = [x, y, z].map(|e| ask(e, 2.0, G2));
    let got = run(&body, &asks).unwrap();
    let b = &got.done.body;
    sound(b);
    // the step's 8 faces, 3 rounds and 6 patches
    assert_eq!(b.faces().len(), 17);
    assert_eq!(got.fills().len(), 1);
    assert_eq!(got.fills()[0].faces().len(), 6);
    // the rounds end at the rule's setback, 1.5 r, on their faces
    for q in [
        p(18.0, 0.0, 8.0),
        p(18.0, 2.0, 10.0),
        p(17.0, 3.0, 10.0),
        p(15.0, 3.0, 12.0),
        p(15.0, 2.0, 13.0),
        p(13.0, 0.0, 13.0),
    ] {
        assert!(
            b.vertices().any(|v| (v.point() - q).length() < 1e-9),
            "no vertex at {q:?}"
        );
    }
    // the volume by this file's own quadrature, and scx's to seven places: the pin's,
    // 8997.306466, runs the rounds into the fill past their rails' room on the two convex faces
    // and hooks there (`bug:g2-setback-fill-hooks`); the quadrature agrees with each
    let a = 4.0 - core::f64::consts::PI;
    let planes =
        15.0 * (200.0 - a) + 15.0 * 400.0 + 20.0 * (450.0 + a) + 10.0 * 600.0 + 10.0 * (300.0 - a);
    let rounds = 2.0 * a * (17.0 - 12.0 - 7.0);
    let out = Vec3::new(1.0, -1.0, 1.0);
    let own = (planes + rounds + fill_flux(b, &got, out)) / 3.0;
    let v = vol(b);
    assert!((v / own - 1.0).abs() < 1e-9, "{v} {own}");
    assert!((v / 8_999.292_855 - 1.0).abs() < 1e-9, "{v}");
    let again = run(&body, &asks).unwrap();
    assert_eq!(
        scx_record::encode(b).unwrap(),
        scx_record::encode(&again.done.body).unwrap()
    );
}

/// Every seam of the rounds and the fill is of equal curvature, measured on the body.
#[test]
fn the_fill_s_seams_are_curvature_continuous() {
    let body = step();
    let asks = corner(&body).map(|e| ask(e, 2.0, G2));
    let got = run(&body, &asks).unwrap();
    let b = &got.done.body;
    let mut seen = 0;
    let mut worst = [0.0_f64; 2];
    for &f in got.fills()[0].faces() {
        let mine = b.face(f).unwrap();
        for u in mine.loops().flat_map(scx_brep::Loop::uses) {
            let e = b.edge(u.edge().id()).unwrap();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("a seam without a curve");
            };
            let beside = e
                .uses()
                .map(scx_brep::Use::face)
                .find(|g| g.id() != f)
                .unwrap();
            for i in 1..16 {
                let t = interval.evaluate(f64::from(i) / 16.0);
                let at = curve.point(t);
                let d = (curve.point(t + 1e-6) - at).normalized().unwrap().as_vec();
                let (n, k) = bent(mine.surface(), at, d, Vec3::new(1.0, -1.0, 1.0));
                let d = (d - n * d.dot(n)).normalized().unwrap().as_vec();
                let (n, k2) = (n, bent(mine.surface(), at, d, n).1);
                assert!((k[0] - k2[0]).abs() < 1e-5);
                let (m, l) = bent(beside.surface(), at, d, n);
                worst[0] = worst[0].max((n - m).length());
                for (k, l) in k2.iter().zip(l) {
                    worst[1] = worst[1].max((k - l).abs());
                }
            }
            seen += 1;
        }
    }
    assert!(worst[0] < 1e-9 && worst[1] < 1e-7, "{worst:?}");
    // 3 sections, 6 spring halves and 9 inner edges twice
    assert_eq!(seen, 27);
}

/// Row `PF2650` (contributed by `@AlexMitchellMus`, scx PR #3): the minimum-variation fill,
/// asked for, at the corner of both convexities (held, as the planar fill is, to the fold
/// test only): a sound solid of one fill of six patches, its volume this file's own
/// quadrature's.
#[test]
fn the_minimum_variation_fill_asked_for_meets_rounds_of_both_convexities() {
    let body = step();
    let [x, y, z] = corner(&body);
    let asks = [x, y, z].map(|e| ask(e, 2.0, G2));
    let opts = BlendOptions {
        order2_fill: Order2Fill::MinimumVariation,
        ..BlendOptions::default()
    };
    let got = run_with(&body, &asks, &opts).unwrap();
    let b = &got.done.body;
    sound(b);
    assert_eq!(got.fills().len(), 1);
    assert_eq!(got.fills()[0].faces().len(), 6);
    let a = 4.0 - core::f64::consts::PI;
    let planes =
        15.0 * (200.0 - a) + 15.0 * 400.0 + 20.0 * (450.0 + a) + 10.0 * 600.0 + 10.0 * (300.0 - a);
    let rounds = 2.0 * a * (17.0 - 12.0 - 7.0);
    let out = Vec3::new(1.0, -1.0, 1.0);
    let own = (planes + rounds + fill_flux(b, &got, out)) / 3.0;
    let v = vol(b);
    assert!((v / own - 1.0).abs() < 1e-9, "{v} {own}");
}
