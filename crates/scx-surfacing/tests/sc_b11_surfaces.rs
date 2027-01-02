// Written for solidcorex. Apache-2.0.
//! SolidCraft boundary-network and bridge tests of batch B11 (row PF3018) as scx library
//! tests of `scx_surfacing::bridge`, judged by closed forms:
//!
//! - `kernel-solidcore/src/boundary_network.rs::a_circle_of_four_tangent_arcs_is_its_flat_disc`,
//!   `a_stadium_is_its_flat_face` and `coplanar_sketch_curves_give_a_plane`: curves on one
//!   plane bound a face on that plane, of the area they enclose, whether their corners are
//!   square or tangent (each arc running on into the next).
//! - `kernel-solidcore/src/boundary_network.rs::arcs_past_a_quarter_turn_build_on_their_circle`:
//!   arcs of 180 and 270 degrees, lofted and patched between two heights, lie on the faces
//!   built through them, and the patches on their cylinder; so does the loft between the two
//!   arc edges of the sheet extruded from the 270 degree arc.
//! - `kernel-solidcore/src/bridge_tests.rs::a_blend_between_offset_strips_is_the_cubic_hermite_strip`:
//!   the G1 blend between two parallel straight rims is the cubic Bezier that leaves each top
//!   face along it at a third of the chord, at every station; its normal is the faces' along
//!   both rims.
//! - `kernel-solidcore/src/bridge_tests.rs::a_blend_between_offset_tubes_reads_stations_on_the_walls_seams`:
//!   a blend from a radius-10 tube's rim to a radius-6 one standing 8 off its axis builds at
//!   G1, G2 and G3, on both rims.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_bodyq::closest_to_point;
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::{Circle, Curve};
use scx_make::{EndOrder, PatchSide, Span, extrude_sheet};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Polycurve, Segment};
use scx_surface::Surface;
use scx_surfacing::bridge::{
    BoundaryCurve, BridgeError, Bridged, ChainSide, CurveSource, blend_between, boundary_surface,
};
use scx_testkit::bodies::made::{block, cylinder};

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn side(curve: Curve, lo: f64, hi: f64) -> BoundaryCurve {
    BoundaryCurve {
        source: CurveSource::Side(PatchSide::new(curve, Extent1d::new(lo, hi).unwrap())),
        order: EndOrder::G0,
        strength: None,
    }
}

/// The arc of radius `r` about `c` in the plane `z = c.z`, from angle `start` by `sweep`
/// (negative: clockwise, as the pin's sketch arcs run).
fn arc(c: Point3, r: f64, start: f64, sweep: f64) -> BoundaryCurve {
    let (z, a0) = if sweep >= 0.0 {
        (v(0.0, 0.0, 1.0), start)
    } else {
        // the circle seen from below runs clockwise: angle t there is -t here
        (v(0.0, 0.0, -1.0), -start)
    };
    let f = Frame::new(c, z, v(1.0, 0.0, 0.0)).unwrap();
    let circle = Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
    side(Curve::Circle(circle), a0, a0 + sweep.abs())
}

fn line(a: Point3, b: Point3) -> BoundaryCurve {
    BoundaryCurve {
        source: CurveSource::Points(vec![a, b]),
        order: EndOrder::G0,
        strength: None,
    }
}

fn network(u: &[BoundaryCurve], w: &[BoundaryCurve]) -> (Brep, FaceId) {
    let m = boundary_surface(u, w, &mut PlainCx::new().cx(&doc())).unwrap();
    (m.body, m.faces.face)
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn clean_sheet(b: &Brep, what: &str) {
    let r = scx_check::check(b, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert!(r.is_clean() && r.class != Class::Solid, "{what}: {r:?}");
}

/// Points of the face's surface over the face's uv box, `n` by `m` steps.
fn grid(b: &Brep, f: FaceId, n: u32, m: u32) -> Vec<Point3> {
    let face = b.face(f).unwrap();
    let s = face.surface();
    let e = face.uv_box().unwrap();
    let (lo, hi) = (e.min(), e.max());
    let mut out = Vec::new();
    for i in 0..=n {
        for j in 0..=m {
            out.push(s.point(Point2::new(
                lo.x + (hi.x - lo.x) * f64::from(i) / f64::from(n),
                lo.y + (hi.y - lo.y) * f64::from(j) / f64::from(m),
            )));
        }
    }
    out
}

/// The face's surface lies on the plane at height `z` (a plane: its frame).
fn flat_at(b: &Brep, f: FaceId, z: f64, what: &str) {
    if let Surface::Plane(pl) = b.face(f).unwrap().surface() {
        let n = pl.frame().z();
        assert!(n.x == 0.0 && n.y == 0.0, "{what}: {pl:?}");
        assert!((pl.frame().origin().z - z).abs() < 1e-12, "{what}: {pl:?}");
        return;
    }
    for q in grid(b, f, 8, 8) {
        assert!((q.z - z).abs() < 1e-9, "{what}: {q:?}");
    }
}

#[test]
fn a_circle_of_four_tangent_arcs_is_its_flat_disc() {
    let c = p(0.0, 0.0, 2.0);
    let q = |k: f64| arc(c, 50.0, k * FRAC_PI_2, FRAC_PI_2);
    let (disc, f) = network(&[q(0.0), q(2.0)], &[q(1.0), q(3.0)]);
    assert_eq!(disc.edges().count(), 4, "one edge per arc");
    let a = area_of(&disc);
    assert!((a - 2500.0 * PI).abs() < 1e-9 * 2500.0 * PI, "area {a}");
    flat_at(&disc, f, 2.0, "disc");
    clean_sheet(&disc, "disc");
    // the same four corners joined by lines: square corners, the square
    let (s, n) = (50.0, -50.0);
    let (square, f) = network(
        &[
            line(p(s, 0.0, 2.0), p(0.0, s, 2.0)),
            line(p(n, 0.0, 2.0), p(0.0, n, 2.0)),
        ],
        &[
            line(p(0.0, s, 2.0), p(n, 0.0, 2.0)),
            line(p(0.0, n, 2.0), p(s, 0.0, 2.0)),
        ],
    );
    clean_sheet(&square, "square");
    let a = area_of(&square);
    assert!((a - 5000.0).abs() < 1e-9 * 5000.0, "area {a}");
    flat_at(&square, f, 2.0, "square");
}

/// The stadium on `z = 3`: half circles of radius 5 below `y = 0` and above `y = 8`, joined by
/// the lines `x = 0` and `x = 10`.
fn stadium() -> (Brep, FaceId) {
    network(
        &[
            arc(p(5.0, 0.0, 3.0), 5.0, PI, PI),
            arc(p(5.0, 8.0, 3.0), 5.0, PI, -PI),
        ],
        &[
            line(p(0.0, 0.0, 3.0), p(0.0, 8.0, 3.0)),
            line(p(10.0, 0.0, 3.0), p(10.0, 8.0, 3.0)),
        ],
    )
}

#[test]
fn a_stadium_is_its_flat_face() {
    let (b, _) = stadium();
    let want = 80.0 + 25.0 * PI;
    let a = area_of(&b);
    assert!((a - want).abs() < 1e-9 * want, "area {a} vs {want}");
    clean_sheet(&b, "stadium");
}

/// #23407: three sides, one corner tangent: the half circle below `[0, 10]` on the x axis, the
/// line up from its end `(10, 0)` to `(10, 8)` that runs on from it, the line back to the
/// origin, and the side across from the half circle collapsed to the apex `(10, 8)`: the flat
/// face of the loop, of area `40 + 12.5 pi`.
#[test]
fn a_three_sided_loop_with_a_tangent_corner_is_its_flat_face() {
    let apex = BoundaryCurve {
        source: CurveSource::Point(p(10.0, 8.0, 0.0)),
        order: EndOrder::G0,
        strength: None,
    };
    let (b, f) = network(
        &[arc(p(5.0, 0.0, 0.0), 5.0, PI, PI), apex],
        &[
            line(p(10.0, 8.0, 0.0), p(0.0, 0.0, 0.0)),
            line(p(10.0, 0.0, 0.0), p(10.0, 8.0, 0.0)),
        ],
    );
    let want = 40.0 + 12.5 * PI;
    let a = area_of(&b);
    assert!((a - want).abs() < 1e-9 * want, "area {a} vs {want}");
    flat_at(&b, f, 0.0, "three sides");
    clean_sheet(&b, "three sides");
}

/// #23407: the circle of four arcs with a line across it as well, from `a2` to `a4`. Only a
/// network of its sides alone is its flat face (the region inside the loop would leave out any
/// part of an inner curve that ran outside it): with the inner curve the flat corners are
/// refused, naming an arc of each family and the corner they meet at.
#[test]
fn a_circle_with_a_curve_inside_is_refused_at_a_corner() {
    let q = |k: f64| arc(p(0.0, 0.0, 0.0), 50.0, k * FRAC_PI_2, FRAC_PI_2);
    let h = 50.0 / 2f64.sqrt();
    let e = boundary_surface(
        &[q(0.0), line(p(-h, h, 0.0), p(h, -h, 0.0)), q(2.0)],
        &[q(1.0), q(3.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    let BridgeError::FlatCorner { u, v, at } = e else {
        panic!("{e:?}");
    };
    assert!([0, 2].contains(&u) && [3, 4].contains(&v), "{e:?}");
    let corners = [(50.0, 0.0), (0.0, 50.0), (-50.0, 0.0), (0.0, -50.0)];
    assert!(
        corners
            .iter()
            .any(|&(x, y)| at.distance(p(x, y, 0.0)) < 1e-9),
        "{e:?}"
    );
}

/// #23407: a loop out of any one plane with two tangent corners: the half circle in `z = 0`
/// from the origin through `(5, -5, 0)` to `(10, 0, 0)`, quarter arcs of radius 8 rising from
/// its ends in the planes `x = 0` and `x = 10` (each leaving along `+y`, the way the half circle
/// runs there), and the line across their tops at `y = z = 8`. No surface through these sides
/// has a corner the check accepts where a rise runs on into the half circle, and no plane holds
/// them: refused, naming the half circle, a rise and the corner.
#[test]
fn a_loop_out_of_plane_with_tangent_corners_is_refused_at_a_corner() {
    let rise = |x: f64| {
        let f = Frame::new(p(x, 0.0, 8.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)).unwrap();
        let c = Circle::new(f, Length::from_mm(8.0), Sense::Forward).unwrap();
        side(Curve::Circle(c), -FRAC_PI_2, 0.0)
    };
    let e = boundary_surface(
        &[
            arc(p(5.0, 0.0, 0.0), 5.0, PI, PI),
            line(p(0.0, 8.0, 8.0), p(10.0, 8.0, 8.0)),
        ],
        &[rise(0.0), rise(10.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    let BridgeError::FlatCorner { u, v, at } = e else {
        panic!("{e:?}");
    };
    let named = (u, v, at.distance(p(0.0, 0.0, 0.0)) < 1e-9);
    let other = (u, v, at.distance(p(10.0, 0.0, 0.0)) < 1e-9);
    assert!(named == (0, 2, true) || other == (0, 3, true), "{e:?}");
}

/// The face's normal at the middle of its uv box (a sheet: the surface's own normal).
fn normal_of(b: &Brep, f: FaceId) -> Vec3 {
    let face = b.face(f).unwrap();
    let e = face.uv_box().unwrap();
    let (lo, hi) = (e.min(), e.max());
    let mid = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
    face.surface()
        .normal(mid, [Approach::Above; 2])
        .unwrap()
        .as_vec()
}

/// Whether a normal that is `-z` or `+z` (a face in a plane `z = c`) is `+z`.
fn up(n: Vec3, what: &str) -> bool {
    assert!(n.x.abs() < 1e-12 && n.y.abs() < 1e-12, "{what}: {n:?}");
    n.z > 0.0
}

/// PF3065 review (A): the plane route's normal follows the patch route's, `u x v` of the first
/// v-curve and the u-curve it starts on as they are drawn (PF12267, #2640). The four corners of the circle
/// of radius 50 joined by quarter arcs (tangent corners: the plane route) and by lines (square
/// corners: the Coons patch), all drawn counter-clockwise, in three family orders: each order
/// gives the disc and the square the same normal, `+z`.
#[test]
fn a_flat_loop_takes_the_normal_the_patch_of_its_sides_has() {
    let q = |k: f64| arc(p(0.0, 0.0, 2.0), 50.0, k * FRAC_PI_2, FRAC_PI_2);
    // quarter arc k runs from corner k to corner k + 1
    let corner = |k: u32| match k % 4 {
        0 => p(50.0, 0.0, 2.0),
        1 => p(0.0, 50.0, 2.0),
        2 => p(-50.0, 0.0, 2.0),
        _ => p(0.0, -50.0, 2.0),
    };
    let l = |k: u32| line(corner(k), corner(k + 1));
    let orders: [[u32; 4]; 3] = [[0, 2, 1, 3], [2, 0, 1, 3], [1, 3, 0, 2]];
    let mut seen = Vec::new();
    for [a, b, c, d] in orders {
        let qa = |k: u32| q(f64::from(k));
        let (disc, f) = network(&[qa(a), qa(b)], &[qa(c), qa(d)]);
        assert!(matches!(disc.face(f).unwrap().surface(), Surface::Plane(_)));
        let what = format!("order {a} {b} {c} {d}");
        let nd = up(normal_of(&disc, f), &what);
        let (square, g) = network(&[l(a), l(b)], &[l(c), l(d)]);
        let ns = up(normal_of(&square, g), &what);
        assert_eq!(nd, ns, "{what}: disc {nd}, square {ns}");
        seen.push(nd);
    }
    assert_eq!(seen, [true; 3], "drawn counter-clockwise, in every order");
}

/// PF3065 review (A): the three-sided loop with a tangent corner, its families swapped (the
/// lines as the u-curves, the half circle and the apex as the v-curves): `v` is the half circle,
/// drawn from (0, 0) to (10, 0), and `u` the line it starts on, drawn down to (0, 0), so the
/// normal is `+z` (PF12267, #2640). As given, `v` is that line and `u` the half circle, which
/// stands for the apex the line starts on: `-z`.
#[test]
fn a_three_sided_loop_keeps_the_patch_normal_with_its_families_swapped() {
    let apex = || BoundaryCurve {
        source: CurveSource::Point(p(10.0, 8.0, 0.0)),
        order: EndOrder::G0,
        strength: None,
    };
    let half = || arc(p(5.0, 0.0, 0.0), 5.0, PI, PI);
    let lines = || {
        [
            line(p(10.0, 8.0, 0.0), p(0.0, 0.0, 0.0)),
            line(p(10.0, 0.0, 0.0), p(10.0, 8.0, 0.0)),
        ]
    };
    let want = 40.0 + 12.5 * PI;
    let (b, f) = network(&lines(), &[half(), apex()]);
    let a = area_of(&b);
    assert!((a - want).abs() < 1e-9 * want, "area {a} vs {want}");
    clean_sheet(&b, "swapped");
    assert!(up(normal_of(&b, f), "swapped"));
    let (b, f) = network(&[half(), apex()], &lines());
    assert!(!up(normal_of(&b, f), "as given"));
}

/// PF3065 review (B): two half circles and one line across from a tangent corner are no loop:
/// the plane route takes two curves each way, so the flat corner is refused as such, not as a
/// plane region that does not close.
#[test]
fn two_curves_and_one_across_with_a_flat_corner_are_refused_at_the_corner() {
    let e = boundary_surface(
        &[
            arc(p(5.0, 0.0, 3.0), 5.0, PI, PI),
            arc(p(5.0, 8.0, 3.0), 5.0, PI, -PI),
        ],
        &[line(p(0.0, 0.0, 3.0), p(0.0, 8.0, 3.0))],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    assert!(matches!(e, BridgeError::FlatCorner { .. }), "{e:?}");
}

#[test]
fn coplanar_sketch_curves_give_a_plane() {
    let (b, f) = stadium();
    flat_at(&b, f, 3.0, "stadium");
}

/// The distance from `q` to the body's faces.
fn off_face(b: &Brep, q: Point3) -> f64 {
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    closest_to_point(b, &faces, &[], q, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap()
        .distance
        .mm()
}

#[test]
fn arcs_past_a_quarter_turn_build_on_their_circle() {
    let r = 300.0;
    let tol = 1e-6;
    let on_face = |b: &Brep, sweep: f64, z: f64| {
        for k in 0..=90 {
            let a = sweep * f64::from(k) / 90.0;
            let q = p(r * fmath::cos(a), r * fmath::sin(a), z);
            let d = off_face(b, q);
            assert!(d < tol, "sweep {sweep}: {q:?} is {d} from the face");
        }
    };
    let on_cylinder = |b: &Brep, f: FaceId| {
        for q in grid(b, f, 40, 10) {
            let off = (fmath::hypot(q.x, q.y) - r).abs();
            assert!(off < tol, "{q:?} is {off} off the cylinder");
        }
    };
    let o = |z: f64| p(0.0, 0.0, z);
    let (loft, _) = network(
        &[arc(o(0.0), r, 0.0, PI), arc(o(200.0), r, 0.0, 1.5 * PI)],
        &[],
    );
    on_face(&loft, PI, 0.0);
    on_face(&loft, 1.5 * PI, 200.0);
    clean_sheet(&loft, "loft");
    for sweep in [PI, 1.5 * PI] {
        let end = p(r * fmath::cos(sweep), r * fmath::sin(sweep), 0.0);
        let (patch, f) = network(
            &[arc(o(0.0), r, 0.0, sweep), arc(o(200.0), r, 0.0, sweep)],
            &[
                line(p(r, 0.0, 0.0), p(r, 0.0, 200.0)),
                line(end, end + v(0.0, 0.0, 200.0)),
            ],
        );
        on_face(&patch, sweep, 0.0);
        on_face(&patch, sweep, 200.0);
        on_cylinder(&patch, f);
        clean_sheet(&patch, &format!("patch {sweep}"));
    }
    let end = |sweep: f64| Point2::new(r * fmath::cos(sweep), r * fmath::sin(sweep));
    let three = Segment::arc(
        Point2::new(0.0, 0.0),
        end(0.0),
        end(1.5 * PI),
        Sense::Forward,
    );
    let profile = Polycurve::new(vec![three], doc().resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(200.0));
    let wall = extrude_sheet(
        &profile,
        &Frame::WORLD,
        span,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let rim = |z: f64| BoundaryCurve {
        source: CurveSource::Edge {
            body: wall.clone(),
            edge: edge_through(&wall, p(end(0.75 * PI).x, end(0.75 * PI).y, z)),
        },
        order: EndOrder::G0,
        strength: None,
    };
    let (edged, f) = network(&[rim(0.0), rim(200.0)], &[]);
    on_face(&edged, 1.5 * PI, 0.0);
    on_face(&edged, 1.5 * PI, 200.0);
    on_cylinder(&edged, f);
    clean_sheet(&edged, "between the sheet's edges");
}

fn at(out: &Bridged, u: f64, w: f64) -> Point3 {
    Point3::from_array(out.surface.point([u, w], [Approach::Above; 2]).unwrap())
}

/// The edge of `b` whose middle is `m`.
fn edge_through(b: &Brep, m: Point3) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                curve
                    .point(0.5 * (interval.min() + interval.max()))
                    .distance(m)
                    < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge through {m:?}"))
        .id()
}

fn chain_side<'a>(body: &'a Brep, chain: &'a [EdgeId], order: EndOrder) -> ChainSide<'a> {
    ChainSide {
        body,
        chain,
        order,
        align: None,
        seam: None,
    }
}

#[test]
fn a_blend_between_offset_strips_is_the_cubic_hermite_strip() {
    let bar = |y: f64, z: f64| {
        let f = Frame::new(p(0.0, y, z), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap();
        block(&f, [40.0, 10.0, 10.0].map(Length::from_mm), &doc())
            .unwrap()
            .body
    };
    let (a, b) = (bar(0.0, 0.0), bar(20.0, 5.0));
    let ea = [edge_through(&a, p(20.0, 10.0, 10.0))];
    let eb = [edge_through(&b, p(20.0, 20.0, 15.0))];
    let out = blend_between(
        &chain_side(&a, &ea, EndOrder::G1),
        &chain_side(&b, &eb, EndOrder::G1),
        [0.0, 0.0],
        9,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let chord = 125f64.sqrt();
    let control = [
        (10.0, 10.0),
        (10.0 + chord / 9.0, 10.0),
        (20.0 - chord / 9.0, 15.0),
        (20.0, 15.0),
    ];
    let bezier = |t: f64| {
        let s = 1.0 - t;
        let w = [s * s * s, 3.0 * t * s * s, 3.0 * t * t * s, t * t * t];
        control
            .iter()
            .zip(w)
            .fold((0.0, 0.0), |(y, z), ((cy, cz), w)| (y + cy * w, z + cz * w))
    };
    let h = 1e-6;
    for i in 0..=8 {
        let w = f64::from(i) / 8.0;
        for j in 0..=10 {
            let u = f64::from(j) / 10.0;
            let q = at(&out.faces[0].blend, u, w);
            let (y, z) = bezier(u);
            assert!(
                (q.y - y).abs() < 1e-9 && (q.z - z).abs() < 1e-9,
                "at ({u}, {w}): {q:?} vs the Hermite strip ({y}, {z})"
            );
        }
        // G1 at both rims: the normal is the top faces' (+-z)
        for u in [0.0, 1.0] {
            let du = if u == 0.0 { h } else { -h };
            let dw = if w < 1.0 { h } else { -h };
            let q = at(&out.faces[0].blend, u, w);
            let n = (at(&out.faces[0].blend, u + du, w) - q)
                .cross(at(&out.faces[0].blend, u, w + dw) - q);
            let n = n.normalized().unwrap();
            assert!(n.z.abs() > 1.0 - 1e-8, "at ({u}, {w}): {n:?}");
        }
    }
}

#[test]
fn a_blend_between_offset_tubes_reads_stations_on_the_walls_seams() {
    let tube = |c: Point3, r: f64, h: f64, keep_top: bool| {
        let f = Frame::new(c, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap();
        let m = cylinder(&f, Length::from_mm(r), Length::from_mm(h), &doc()).unwrap();
        let gone = if keep_top {
            vec![m.faces.bottom]
        } else {
            vec![m.faces.bottom, m.faces.top]
        };
        m.body.without_faces(&gone, &doc()).unwrap()
    };
    let low = tube(p(0.0, 0.0, 0.0), 10.0, 30.0, false);
    let high = tube(p(8.0, 0.0, 50.0), 6.0, 25.0, true);
    let rim = |b: &Brep, z: f64| -> Vec<EdgeId> {
        b.edges()
            .filter(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    let mid = 0.5 * (interval.min() + interval.max());
                    (curve.point(interval.min()).z - z).abs() < 1e-9
                        && (curve.point(mid).z - z).abs() < 1e-9
                }
                EdgeShape::Collapsed => false,
            })
            .map(scx_brep::Edge::id)
            .collect()
    };
    let (ra, rb) = (rim(&low, 30.0), rim(&high, 50.0));
    assert!(!ra.is_empty() && !rb.is_empty());
    for order in [EndOrder::G1, EndOrder::G2, EndOrder::G3] {
        let out = blend_between(
            &chain_side(&low, &ra, order),
            &chain_side(&high, &rb, order),
            [0.0, 0.0],
            41,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap_or_else(|e| panic!("{order:?}: {e:?}"));
        assert!(out.closed, "{order:?}");
        // the rims stray past the zone between 41 stations; the blend refines them until its
        // certified boundary gap is within the zone (row PF3068)
        let zone = doc().resolution().zone().mm();
        let gap = out.gap.upper();
        assert!(gap <= zone, "{order:?}: gap {gap} past the zone {zone}");
        assert!(
            out.faces[0].stations > 41,
            "{order:?}: {} stations",
            out.faces[0].stations
        );
        for i in 0..=40 {
            let w = f64::from(i) / 40.0;
            let (q0, q1) = (
                at(&out.faces[0].blend, 0.0, w),
                at(&out.faces[0].blend, 1.0, w),
            );
            let gap0 = (fmath::hypot(q0.x, q0.y) - 10.0)
                .abs()
                .max((q0.z - 30.0).abs());
            let gap1 = (fmath::hypot(q1.x - 8.0, q1.y) - 6.0)
                .abs()
                .max((q1.z - 50.0).abs());
            assert!(
                gap0 < 1e-3 && gap1 < 1e-3,
                "{order:?} at {w}: {q0:?} {q1:?}"
            );
        }
    }
}
