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
//!
//! **Five and six rounds** at one corner ([`Spokes`]), by the minimum-variation fill: the same
//! volume taken apart from the corner, each round's wall square to its edge.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::collections::BTreeSet;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, InsertError, Order2Fill, SetBack, Size, blend_with,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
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

/// The flux of `x - V`, `V` the corner at `corner`, out through the fill's patches, each over its
/// whole square in 8 x 8 parts. All patches have one orientation, outward at the centre, which is
/// the corner of the last half of them and where the outward normal is along `out`.
fn fill_flux(b: &Brep, made: &Blended, corner: Point3, out: Vec3) -> f64 {
    let jet = |f, u, v| {
        let surface = b.face(f).unwrap().surface();
        let s = surface.jet::<1>(Point2::new(u, v), [Approach::Above; 2]);
        let [x, su, sv] = [[0, 0], [1, 0], [0, 1]].map(|[i, j]| s.get(i, j).unwrap());
        (x - (corner - Point3::ORIGIN), su.cross(sv))
    };
    let faces = made.fills()[0].faces();
    let sign = jet(faces[faces.len() / 2], 0.0, 0.0).1.dot(out).signum();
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
    // the volume by this file's own quadrature, and scx's to nine places: mixed-convexity
    // corners route through `mvs::mvs_fill_g2`, sweeping the reflex face's spring curve cleanly
    // outward toward the rail crossing with non-recoil setback monotonicity (the old
    // unconstrained planar fill gave 8_999.292_855; the pin's hooked fill 8_997.306_466;
    // the unconstrained MVS fill 8_996.130_051).
    let a = 4.0 - core::f64::consts::PI;
    let planes =
        15.0 * (200.0 - a) + 15.0 * 400.0 + 20.0 * (450.0 + a) + 10.0 * 600.0 + 10.0 * (300.0 - a);
    let rounds = 2.0 * a * (17.0 - 12.0 - 7.0);
    let out = Vec3::new(1.0, -1.0, 1.0);
    let own = (planes + rounds + fill_flux(b, &got, AT, out)) / 3.0;
    let v = vol(b);
    assert!((v / own - 1.0).abs() < 1e-9, "{v} {own}");
    assert!((v / 8_995.145_187 - 1.0).abs() < 1e-9, "{v}");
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
    let own = (planes + rounds + fill_flux(b, &got, AT, out)) / 3.0;
    let v = vol(b);
    assert!((v / own - 1.0).abs() < 1e-9, "{v} {own}");
}

/// A solid whose corner at the origin has an edge to each of `ends`, anticlockwise from above: a
/// plane between two neighbours, a wall square to each edge at its end, and a floor 20 below.
struct Spokes {
    ends: Vec<Vec3>,
    body: Brep,
    /// Its volume, from its faces' corners.
    volume: f64,
}

impl Spokes {
    fn new(ends: &[[f64; 3]]) -> Self {
        let n = ends.len();
        let ends: Vec<Vec3> = ends.iter().copied().map(Vec3::from_array).collect();
        // where three planes meet, each a normal and its product with the plane's points
        let meet = |[a, b, c]: [(Vec3, f64); 3]| {
            let (bc, ca, ab) = (b.0.cross(c.0), c.0.cross(a.0), a.0.cross(b.0));
            (bc * a.1 + ca * b.1 + ab * c.1) * (1.0 / a.0.dot(bc))
        };
        // beside face `m`, between the edges `m - 1` and `m`: their walls and a third plane
        let beside = |m: usize, third: Option<f64>| {
            let (a, b) = (ends[(m + n - 1) % n], ends[m]);
            let third = third.map_or_else(|| (a.cross(b), 0.0), |z| (Vec3::new(0.0, 0.0, 1.0), z));
            meet([(a, a.dot(a)), (b, b.dot(b)), third])
        };
        let mut at = vec![Vec3::default()];
        at.extend(&ends);
        at.extend((0..n).map(|m| beside(m, None)));
        at.extend((0..n).map(|m| beside(m, Some(-20.0))));
        let end = |m: usize| 1 + m % n;
        let rim = |m: usize| 1 + n + m % n;
        let low = |m: usize| 1 + 2 * n + m % n;
        let mut faces: Vec<Vec<usize>> = Vec::new();
        faces.extend((0..n).map(|m| vec![0, end(m + n - 1), rim(m), end(m)]));
        faces.extend((0..n).map(|m| vec![low(m), low(m + 1), rim(m + 1), end(m), rim(m)]));
        faces.push((0..n).rev().map(low).collect());
        // the tetrahedra from the origin to each face's fan
        let fan = |f: &Vec<usize>| -> f64 {
            let of = |i: usize| at[f[i]].cross(at[f[i + 1]]).dot(at[f[0]]);
            (1..f.len() - 1).map(of).sum()
        };
        let volume = faces.iter().map(fan).sum::<f64>() / 6.0;
        let points: Vec<Point3> = at.iter().map(|&x| Point3::ORIGIN + x).collect();
        let faces: Vec<&[usize]> = faces.iter().map(Vec::as_slice).collect();
        let body = crate::two_end_faces::polyhedron(&points, &faces);
        Self { ends, body, volume }
    }

    /// G2 rounds of radius `r` on every edge at the corner, set back by `setback`, filled by the
    /// minimum-variation fill.
    fn blend(&self, r: f64, setback: f64) -> Result<Blended, InsertError> {
        let edges: Vec<EdgeId> = self
            .ends
            .iter()
            .map(|&e| edge_at(&self.body, Point3::ORIGIN + e * 0.5))
            .collect();
        let corner = self.body.vertices().find(|v| v.point() == Point3::ORIGIN);
        let corner = corner.unwrap().id();
        let back = |&edge: &EdgeId| SetBack {
            edge,
            vertex: Some(corner),
            distance: mm(setback),
        };
        let opts = BlendOptions {
            setbacks: edges.iter().map(back).collect(),
            order2_fill: Order2Fill::MinimumVariation,
            ..BlendOptions::default()
        };
        let asks: Vec<BlendAsk> = edges.iter().map(|&e| ask(e, r, G2)).collect();
        run_with(&self.body, &asks, &opts)
    }

    /// What `got`, this blended by rounds of radius `r` set back by `setback`, has to enclose. The
    /// faces at the corner have no flux of `x`. A round of length `l` whose section cuts off the
    /// area `a` (the circle's: the section is of equal area) has `2 a l`, and the wall at the
    /// edge's end, `h` from the corner, changes by `a`: both taken off at a convex edge and added
    /// at a concave one. The fill's is the quadrature of its patches.
    fn enclosed(&self, got: &Blended, r: f64, setback: f64) -> f64 {
        let n = self.ends.len();
        let mut flux = fill_flux(
            &got.done.body,
            got,
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
        );
        for (m, &edge) in self.ends.iter().enumerate() {
            let (before, after) = (self.ends[(m + n - 1) % n], self.ends[(m + 1) % n]);
            let (h, e) = (edge.length(), edge.normalized().unwrap().as_vec());
            let across = |x: Vec3| (x - e * x.dot(e)).normalized().unwrap().as_vec();
            let cos = across(before).dot(across(after));
            let cot_half = ((1.0 + cos) / (1.0 - cos)).sqrt();
            let arc = core::f64::consts::PI - scx_num::fmath::acos(cos);
            let a = r * r * (cot_half - 0.5 * arc);
            let convex = before.cross(edge).dot(after) < 0.0;
            let sign = if convex { -1.0 } else { 1.0 };
            flux += sign * a * (h + 2.0 * (h - setback));
        }
        self.volume + flux / 3.0
    }

    /// The corner blended by rounds of radius `r` set back by `setback`, its fill's middle of degree
    /// `degree`: one fill of two patches an edge, every seam of it and every rail of equal
    /// curvature, nothing found by the check but for the pairs of faces, which it does not ask
    /// ([`Scope::Feature`]), and the volume this file's own.
    fn is_filled(&self, r: f64, setback: f64, degree: usize) {
        let n = self.ends.len();
        assert!((vol(&self.body) / self.volume - 1.0).abs() < 1e-10);
        let got = self.blend(r, setback).unwrap();
        let b = &got.done.body;
        is_clean(b, Scope::Feature);
        // the body's own 2 n + 1, the rounds and the patches
        assert_eq!(b.faces().len(), 5 * n + 1);
        assert_eq!(got.fills().len(), 1);
        let fill = got.fills()[0].faces();
        assert_eq!(fill.len(), 2 * n);
        let Surface::Nurbs(middle) = b.face(fill[n]).unwrap().surface() else {
            panic!("no net");
        };
        assert_eq!(middle.degree(ParamAxis::U), degree);
        // the fill's 6 n edges and the rounds' 2 n rails
        assert_eq!(crate::g2_corner_truth::all_seams_g2(&got), 8 * n);
        let (v, own) = (vol(b), self.enclosed(&got, r, setback));
        assert!((v / own - 1.0).abs() < 1e-9, "{v} {own}");
    }
}

/// The check of `b` at `scope` finds nothing and leaves nothing open, and `b` is a solid.
fn is_clean(b: &Brep, scope: Scope) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, scope).unwrap();
    assert!(report.is_clean(), "{report:?}");
    assert_eq!(report.class, Class::Solid);
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

/// Six edges 60 degrees apart from above, in turn a hollow falling 0.6 and a ridge falling 0.1 for
/// each unit out.
fn six() -> Spokes {
    let h = 10.0 * 3.0_f64.sqrt();
    Spokes::new(&[
        [20.0, 0.0, -12.0],
        [10.0, h, -2.0],
        [-10.0, h, -12.0],
        [-20.0, 0.0, -2.0],
        [-10.0, -h, -12.0],
        [10.0, -h, -2.0],
    ])
}

/// Five uneven edges, the third a hollow: with rounds of radius 0.5 set back by 2 the fill is of
/// degree 8.
fn five_of_degree_8() -> Spokes {
    Spokes::new(&[
        [20.0, 2.0, -10.0],
        [3.0, 20.0, -2.0],
        [-16.0, 12.0, -10.0],
        [-17.0, -10.0, 0.0],
        [4.0, -19.0, -14.0],
    ])
}

/// Five uneven edges, the second a hollow: as [`five_of_degree_8`], of degree 7.
fn five_of_degree_7() -> Spokes {
    Spokes::new(&[
        [19.5, 3.5, -8.0],
        [9.5, 17.5, -16.0],
        [-14.0, 14.5, 0.0],
        [-18.0, -9.0, -2.0],
        [9.5, -17.5, -8.0],
    ])
}

/// Six G2 rounds of radius 0.5, convex and concave in turn, set back by 2: no map of degree 6
/// meets the conditions on the six faces, the fill of degree 7 may fold, a net of the one of
/// degree 8 turns back, and the one of degree 9 is taken.
#[test]
fn six_rounds_convex_and_concave_in_turn_are_filled() {
    six().is_filled(0.5, 2.0, 9);
}

/// Five rounds no two alike, one of them concave, have no map of degree 6 either.
#[test]
fn five_uneven_rounds_are_filled() {
    five_of_degree_8().is_filled(0.5, 2.0, 8);
    five_of_degree_7().is_filled(0.5, 2.0, 7);
}

/// No patch of the six rounds' fill crosses another face. Three patches are asked against every
/// face: at a concave round, at a convex one and in the middle. Turns by a third about the axis and
/// its mirrorings map the corner to itself, and every other patch to one of these.
#[test]
fn the_fill_of_six_rounds_crosses_no_face() {
    let got = six().blend(0.5, 2.0).unwrap();
    let (b, fill) = (&got.done.body, got.fills()[0].faces());
    let pairs: BTreeSet<(FaceId, FaceId)> = [fill[0], fill[1], fill[6]]
        .into_iter()
        .flat_map(|f| b.faces().map(move |g| (f.min(g.id()), f.max(g.id()))))
        .filter(|(f, g)| f != g)
        .collect();
    assert_eq!(pairs.len(), 3 * 30 - 3);
    let pairs: Vec<_> = pairs.into_iter().collect();
    let mut budget = Budget::new(10_000_000);
    let found = scx_check::faces_cross_pairs(b, &pairs, &mut budget, &Stop::new()).unwrap();
    assert_eq!(found, (vec![], vec![]));
}

/// The filled corners by the full check, every pair of faces included.
#[test]
#[ignore = "about 2 min: three full checks of about 40 s"]
fn the_full_check_finds_nothing_on_the_filled_corners() {
    for corner in [six(), five_of_degree_8(), five_of_degree_7()] {
        is_clean(&corner.blend(0.5, 2.0).unwrap().done.body, Scope::Full);
    }
}

/// Five edges 72 degrees apart from above, the third a hollow, set back by 2: no map of degree 6
/// either, and the fills of degree 7, 8 and 9 pass a face by 2e-5, 2e-5 and 1e-4. The refusal names
/// that and the four degrees.
#[test]
fn a_refused_minimum_variation_fill_names_the_degrees_tried() {
    let falls = [12.0, 2.0, 12.0, 2.0, 10.0];
    let ends: Vec<[f64; 3]> = (0..5_u8)
        .zip(falls)
        .map(|(m, fall)| {
            let (sin, cos) = scx_num::fmath::sin_cos(core::f64::consts::TAU * f64::from(m) / 5.0);
            [20.0 * cos, 20.0 * sin, -fall]
        })
        .collect();
    let Err(InsertError::Fill { cause, .. }) = Spokes::new(&ends).blend(0.5, 2.0) else {
        panic!("the corner is filled");
    };
    assert_eq!(cause.name(), "setback_fill_minimum_variation_reaches_face");
    let said = cause.to_string();
    for words in ["minimum-variation", "degree 6, 7, 8 or 9", "off the faces"] {
        assert!(said.contains(words), "{said}");
    }
}
