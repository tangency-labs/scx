// Written for solidcorex. Apache-2.0.
//! SolidCraft's guide-rail loft tests (`loft_rails_tests.rs`, #201, and `loft_rails.rs`),
//! restated on `loft_rails` (solids) and `loft_rails_space` (sheets): the rails are drawn as
//! SolidCraft draws them, polylines through their points (the pin's `polyline_rail`), and the
//! lofts are judged against solids of revolution, prisms and cones, each rail's distance from
//! the loft, and the refusals by name. The lofts to a point on rails are in scx-paths'
//! `tests/sc_b14.rs`.

use core::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::loft::{
    CurveSection, Loft, LoftError, LoftRefusal, LoftRules, Section, SpaceEnds, SpaceLoft,
    SpaceSkin, WireAt, loft, loft_rails, loft_rails_space, unify_columns,
};
use scx_make::{Made, MakeError, RailFault, RailFit};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_surface::Surface;

use super::{
    arc, at, circle, clean, close, measure, p3, plane, polygon, polyline, pt, run, square, v3,
    volume,
};

/// The loft's tolerance as SolidCraft sets it: 1e-4 of the diagonal of the box round the
/// points given (at least 1e-6).
fn tol<'a>(points: impl IntoIterator<Item = &'a Point3>) -> Accuracy {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in points {
        for (k, v) in [p.x, p.y, p.z].into_iter().enumerate() {
            lo[k] = lo[k].min(v);
            hi[k] = hi[k].max(v);
        }
    }
    let d = fmath::hypot(fmath::hypot(hi[0] - lo[0], hi[1] - lo[1]), hi[2] - lo[2]);
    Accuracy::new(Length::from_mm((d * 1e-4).max(1e-6))).unwrap()
}

/// Points along every section's segments, in space.
fn section_points(sections: &[Section]) -> Vec<Point3> {
    sections
        .iter()
        .flat_map(|s| {
            s.segments.iter().flat_map(move |g| {
                (0..=16).map(move |i| {
                    let q = g.point_at(f64::from(i) / 16.0);
                    s.frame.to_world(Point3::new(q.x, q.y, 0.0))
                })
            })
        })
        .collect()
}

/// The bulge of the rails: 0 at both ends, 1 halfway up the 40 mm loft.
fn bulge(z: f64) -> f64 {
    fmath::sin(PI * z / 40.0)
}

/// A rail at angle `a` about the z axis, `r(z)` out from it, from z = 0 to z = 40.
fn around(a: f64, r: impl Fn(f64) -> f64) -> Vec<Point3> {
    let (s, c) = fmath::sin_cos(a);
    (0..=80)
        .map(|i| f64::from(i) * 0.5)
        .map(|z| p3(r(z) * c, r(z) * s, z))
        .collect()
}

/// A rail in the XZ plane at `x(z)`, from z = 0 to z = 40.
fn rail(x: impl Fn(f64) -> f64) -> Vec<Point3> {
    (0..=80)
        .map(|i| f64::from(i) * 0.5)
        .map(|z| p3(x(z), 0.0, z))
        .collect()
}

/// A straight rail up from `(x, y, 0)` to `(x, y, top)`.
fn straight(x: f64, y: f64, top: f64) -> Vec<Point3> {
    (0..=80)
        .map(|i| f64::from(i) * top / 80.0)
        .map(|z| p3(x, y, z))
        .collect()
}

/// Straight rails from `(x0, y0, 0)` to `(x1, y1, 40)`.
fn lines(ends: &[((f64, f64), (f64, f64))]) -> Vec<Vec<Point3>> {
    ends.iter()
        .map(|&((x0, y0), (x1, y1))| {
            (0..=80)
                .map(|i| {
                    let f = f64::from(i) / 80.0;
                    p3(x0 + (x1 - x0) * f, y0 + (y1 - y0) * f, 40.0 * f)
                })
                .collect()
        })
        .collect()
}

/// A quarter-or-more pie of radius 10: the arc from angle 0 by `sweep`, back to the centre,
/// out to the arc's start.
fn pie(sweep: f64) -> Vec<Segment> {
    let (s, c) = fmath::sin_cos(sweep);
    vec![
        arc((0.0, 0.0), 10.0, 0.0, sweep),
        Segment::line(pt(10.0 * c, 10.0 * s), pt(0.0, 0.0)),
        Segment::line(pt(0.0, 0.0), pt(10.0, 0.0)),
    ]
}

/// The half disc of radius 10 over the x axis: the arc, then the diameter back.
fn half() -> Vec<Segment> {
    vec![
        arc((0.0, 0.0), 10.0, 0.0, PI),
        Segment::line(pt(-10.0, 0.0), pt(10.0, 0.0)),
    ]
}

fn rect() -> Vec<Segment> {
    polygon(&[(-20.0, -10.0), (20.0, -10.0), (20.0, 10.0), (-20.0, 10.0)])
}

fn sections(s: &[(f64, Vec<Segment>)]) -> Vec<Section> {
    s.iter()
        .map(|(z, segs)| Section::new(at(*z), segs.clone()))
        .collect()
}

fn railed(sections: &[Section], rails: &[Vec<Point3>], fit: RailFit) -> Result<Brep, MakeError> {
    let curves: Vec<NurbsCurve<3>> = rails.iter().map(|r| polyline(r)).collect();
    let pts = section_points(sections);
    let tol = tol(pts.iter().chain(rails.iter().flatten()));
    run(|cx| {
        loft_rails(
            sections,
            &Loft::new(LoftRules::as_saved()),
            &curves,
            fit,
            tol,
            cx,
        )
    })
    .map(|m| m.body)
}

fn plain(sections: &[Section]) -> Brep {
    run(|cx| loft(sections, &Loft::new(LoftRules::as_saved()), cx))
        .unwrap()
        .body
}

fn refusal(e: MakeError) -> LoftRefusal {
    match e {
        MakeError::Loft(LoftError::Refused(r)) => r,
        other => panic!("not a loft refusal: {other:?}"),
    }
}

/// How far `p` is from the nearest surface of the faces of `b` that `keep` takes.
fn off_faces(b: &Brep, p: Point3, keep: impl Fn(&Surface) -> bool) -> f64 {
    b.faces()
        .filter(|f| keep(f.surface()))
        .map(|f| {
            f.surface()
                .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .foot()
                .distance
        })
        .fold(f64::INFINITY, f64::min)
}

fn off(b: &Brep, p: Point3) -> f64 {
    off_faces(b, p, |_| true)
}

fn worst<'a>(b: &Brep, points: impl IntoIterator<Item = &'a Point3>) -> f64 {
    points.into_iter().map(|p| off(b, *p)).fold(0.0, f64::max)
}

fn bbox(b: &Brep) -> (Point3, Point3) {
    let e = run(|cx| scx_bodyq::tight_body_box(b, cx)).unwrap();
    (e.min(), e.max())
}

/// `loft_rails_tests.rs::a_straight_rail_up_a_cylinder_leaves_it_a_cylinder`: a rail straight
/// up the side of a loft between equal circles changes nothing: the cylinder, `4000 pi`, the
/// plain loft's volume.
#[test]
fn a_straight_rail_up_a_cylinder_leaves_it_a_cylinder() {
    let s = sections(&[(0.0, circle(10.0)), (40.0, circle(10.0))]);
    let b = railed(&s, &[rail(|_| 10.0)], RailFit::Scale).unwrap();
    clean(&b);
    let v = volume(&b);
    assert!(close(v, 4000.0 * PI, 1e-3), "volume {v} vs {}", 4000.0 * PI);
    let p = volume(&plain(&s));
    assert!(close(v, p, 1e-6), "{v} vs the plain loft's {p}");
}

/// `loft_rails_tests.rs::a_bulging_rail_makes_the_solid_of_revolution_of_the_rail`: a rail
/// bulging out to radius 15 halfway up turns the loft into its solid of revolution, `r = 10 +
/// 5 sin(pi z / 40)`, volume `4500 pi + 8000`; three sections give the same solid, and so do
/// the sections given the other way round. The rail is on the loft, the box reaches 15 and
/// runs from z = 0 to 40.
#[test]
fn a_bulging_rail_makes_the_solid_of_revolution_of_the_rail() {
    let want = 4500.0 * PI + 8000.0;
    let r = rail(|z| 10.0 + 5.0 * bulge(z));
    for s in [
        sections(&[(0.0, circle(10.0)), (40.0, circle(10.0))]),
        sections(&[
            (0.0, circle(10.0)),
            (20.0, circle(15.0)),
            (40.0, circle(10.0)),
        ]),
    ] {
        let b = railed(&s, core::slice::from_ref(&r), RailFit::Scale).unwrap();
        clean(&b);
        let n = s.len();
        assert!(
            close(volume(&b), want, 1e-4),
            "{n}: {} vs {want}",
            volume(&b)
        );
        let w = worst(&b, &r);
        assert!(w < 1e-3, "{n}: the rail is {w} mm off the loft");
        let (lo, hi) = bbox(&b);
        assert!(
            (hi.x - 15.0).abs() < 1e-2 && (hi.y - 15.0).abs() < 1e-2,
            "{n}: {lo:?} {hi:?}"
        );
        assert!(
            lo.z.abs() < 1e-4 && (hi.z - 40.0).abs() < 1e-4,
            "{n}: {lo:?} {hi:?}"
        );
    }
    let flipped = sections(&[(40.0, circle(10.0)), (0.0, circle(10.0))]);
    let v = volume(&railed(&flipped, &[r], RailFit::Scale).unwrap());
    assert!(close(v, want, 1e-4), "reversed: {v} vs {want}");
}

/// `loft_rails_tests.rs::a_rail_is_oriented_by_its_first_section_not_its_centroid`: the end on
/// the first section wins even when the other end is nearer its centroid: the rail is on the
/// loft.
#[test]
fn a_rail_is_oriented_by_its_first_section_not_its_centroid() {
    let x = v3(1.0, 0.0, 0.0);
    let z = v3(0.0, 0.0, 1.0);
    let s = [
        Section::new(plane(p3(100.0, 0.0, 0.0), x, z), circle(100.0)),
        Section::new(plane(p3(100.0, 27.0, 0.0), x, z), circle(75.0)),
    ];
    let r = vec![Point3::ORIGIN, p3(25.0, 27.0, 0.0)];
    let b = railed(&s, core::slice::from_ref(&r), RailFit::Scale).unwrap();
    clean(&b);
    let w = worst(&b, &r);
    assert!(w < 1e-2, "the rail is {w} mm off the loft");
}

/// `loft_rails_tests.rs::a_stretching_rail_widens_squares_one_way_and_a_scaling_one_both`: a
/// rail from the middle of a square's side bulging out by 5: stretching widens the squares
/// only across to the rail (`2w x 10`, `w = 5 + 5 sin`, volume `4000 + 8000 / pi`); scaling
/// both ways (`(2w)^2`, volume `6000 + 16000 / pi`).
#[test]
fn a_stretching_rail_widens_squares_one_way_and_a_scaling_one_both() {
    let s = sections(&[(0.0, square(5.0)), (40.0, square(5.0))]);
    let r = rail(|z| 5.0 + 5.0 * bulge(z));
    let b = railed(&s, core::slice::from_ref(&r), RailFit::Stretch).unwrap();
    clean(&b);
    let want = 4000.0 + 8000.0 / PI;
    assert!(
        close(volume(&b), want, 1e-4),
        "stretched: {} vs {want}",
        volume(&b)
    );
    let (lo, hi) = bbox(&b);
    assert!(
        (hi.x - 10.0).abs() < 1e-2 && (hi.y - 5.0).abs() < 1e-4,
        "stretched: {lo:?} {hi:?}"
    );
    let b = railed(&s, &[r], RailFit::Scale).unwrap();
    clean(&b);
    let want = 6000.0 + 16000.0 / PI;
    assert!(
        close(volume(&b), want, 1e-4),
        "scaled: {} vs {want}",
        volume(&b)
    );
    let (lo, hi) = bbox(&b);
    assert!((hi.y - 10.0).abs() < 1e-2, "scaled: {lo:?} {hi:?}");
}

/// `loft_rails_tests.rs::a_vertex_only_one_section_has_takes_a_straight_rail`: a square lofted
/// to the same square with a vertex in the middle of its top side, along a straight rail up
/// that vertex: the vertex splits the first square's top side where it lines up, so the loft
/// is the 20 x 20 x 40 box, the rail on it.
#[test]
fn a_vertex_only_one_section_has_takes_a_straight_rail() {
    let marked = polygon(&[
        (-10.0, -10.0),
        (10.0, -10.0),
        (10.0, 10.0),
        (0.0, 10.0),
        (-10.0, 10.0),
    ]);
    let s = sections(&[(0.0, square(10.0)), (40.0, marked)]);
    let r = straight(0.0, 10.0, 40.0);
    let b = railed(&s, core::slice::from_ref(&r), RailFit::Scale).unwrap();
    clean(&b);
    assert!(close(volume(&b), 16_000.0, 1e-9), "volume {}", volume(&b));
    let w = worst(&b, &r);
    assert!(w < 1e-6, "the rail is {w} mm off the loft");
}

/// `loft_rails_tests.rs::arcs_of_different_turns_take_rails`: a quarter pie to a third-of-a-
/// turn pie along a straight rail up their shared centre corner is the plain loft to a tenth
/// of a percent, between the prisms of the two pies, the rail on it.
#[test]
fn arcs_of_different_turns_take_rails() {
    let s = sections(&[(0.0, pie(PI / 2.0)), (40.0, pie(2.0 * PI / 3.0))]);
    let r = straight(0.0, 0.0, 40.0);
    let b = railed(&s, core::slice::from_ref(&r), RailFit::Scale).unwrap();
    clean(&b);
    let (v, p) = (volume(&b), volume(&plain(&s)));
    assert!(close(v, p, 1e-3), "{v} vs the plain loft's {p}");
    assert!(
        v > 40.0 * 25.0 * PI && v < 40.0 * 100.0 * PI / 3.0,
        "volume {v}"
    );
    let w = worst(&b, &r);
    assert!(w < 1e-6, "the rail is {w} mm off the loft");
}

/// `loft_rails_tests.rs::sections_of_an_arc_and_a_line_take_rails` (#12512): a half disc lofted
/// to itself along a straight rail up the arc's top is the half cylinder, `2000 pi`, exactly
/// the plain loft, its round wall on the circle at every height; and the half disc lofts to a
/// rectangle along a rail bulging from the arc's top, which it follows, its volume between the
/// half cylinder and its own box, the box reaching the rail's 15 and running z = 0 to 40.
/// (SolidCraft's continuum-model figure, 33500.62, is SolidCraft's model of its own stations,
/// not a truth, and is not restated.)
#[test]
fn sections_of_an_arc_and_a_line_take_rails() {
    let s = sections(&[(0.0, half()), (40.0, half())]);
    let b = railed(&s, &[straight(0.0, 10.0, 40.0)], RailFit::Scale).unwrap();
    clean(&b);
    let (v, p) = (volume(&b), volume(&plain(&s)));
    assert!(close(v, 2000.0 * PI, 1e-3), "{v} vs {}", 2000.0 * PI);
    assert!(close(v, p, 1e-6), "{v} vs the plain loft's {p}");
    for z in [5.0, 13.0, 20.0, 31.0] {
        for a in [0.3, 1.1, PI / 2.0, 2.4, 2.9] {
            let (sa, ca) = fmath::sin_cos(a);
            let q = p3(10.0 * ca, 10.0 * sa, z);
            assert!(
                off(&b, q) < 1e-6,
                "{q:?} is {} off the half cylinder",
                off(&b, q)
            );
        }
    }
    let s = sections(&[(0.0, half()), (40.0, rect())]);
    let r: Vec<Point3> = (0..=80)
        .map(|i| f64::from(i) * 0.5)
        .map(|z| p3(0.0, 10.0 + 5.0 * bulge(z), z))
        .collect();
    let pts = section_points(&s);
    let within = tol(pts.iter().chain(&r));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let doc = Document::default();
        let set = Settings::new().with_proofs(proofs);
        let b = loft_rails(
            &s,
            &Loft::new(LoftRules::as_saved()),
            &[polyline(&r)],
            RailFit::Scale,
            within,
            &mut Cx::new(&doc, &set, &mut Scratch::new(), &Stop::new(), &NoTrace),
        )
        .unwrap()
        .body;
        clean(&b);
        let w = worst(&b, &r);
        let within = within.length().mm();
        assert!(
            w <= within,
            "{proofs:?}: {w} mm off, past the loft's {within}"
        );
        // 1.1e-3 off, on 9 wires: held near it, well inside the loft's tolerance of 6.185e-3.
        assert!(w < 1.3e-3, "{proofs:?}: the rail is {w} mm off the loft");
        let (lo, hi) = bbox(&b);
        let d = hi - lo;
        let v = volume(&b);
        assert!(
            v > 40.0 * 50.0 * PI && v < d.x * d.y * d.z,
            "{proofs:?}: volume {v}, box {d:?}"
        );
        assert!(
            hi.y > 15.0 - 1e-2 && lo.z.abs() < 1e-4 && (hi.z - 40.0).abs() < 1e-4,
            "{proofs:?}: {lo:?} {hi:?}"
        );
    }
}

/// `loft_rails_tests.rs::sections_of_an_arc_and_a_line_take_four_rails` (#12512): the half
/// disc to the rectangle guided by four straight rails (the arc's top, its two shoulders and
/// the line's middle, each to the rectangle's edge): every rail within 0.01 of the loft, the
/// volume between the half cylinder and the rectangle's prism, z = 0 to 40.
#[test]
fn sections_of_an_arc_and_a_line_take_four_rails() {
    let s = sections(&[(0.0, half()), (40.0, rect())]);
    let c = 10.0 * FRAC_1_SQRT_2;
    let rails = lines(&[
        ((0.0, 10.0), (0.0, 10.0)),
        ((c, c), (c, 10.0)),
        ((-c, c), (-c, 10.0)),
        ((5.0, 0.0), (5.0, -10.0)),
    ]);
    let b = railed(&s, &rails, RailFit::Scale).unwrap();
    clean(&b);
    let w = worst(&b, rails.iter().flatten());
    assert!(w < 1e-2, "a rail is {w} mm off the loft");
    let v = volume(&b);
    assert!(v > 40.0 * 50.0 * PI && v < 40.0 * 800.0, "volume {v}");
    let (lo, hi) = bbox(&b);
    assert!(
        lo.z.abs() < 1e-4 && (hi.z - 40.0).abs() < 1e-4,
        "{lo:?} {hi:?}"
    );
}

/// `loft_rails_tests.rs::a_cubic_section_and_an_arc_section_take_three_rails`: a cubic section
/// and an arc section guided by three rails: the cubic is not a line, so it may not take the
/// arc's weights. Either the loft is refused as curves that do not pair, or its curved faces
/// pass through the drawn cubic within 2e-5.
#[test]
fn a_cubic_section_and_an_arc_section_take_three_rails() {
    let bow = vec![
        Segment::cubic(pt(-10.0, 0.0), pt(-5.0, 12.0), pt(5.0, 12.0), pt(10.0, 0.0)),
        Segment::line(pt(10.0, 0.0), pt(-10.0, 0.0)),
    ];
    let s = sections(&[(0.0, bow), (40.0, half())]);
    let rails = lines(&[
        ((-10.0, 0.0), (-10.0, 0.0)),
        ((10.0, 0.0), (10.0, 0.0)),
        ((0.0, 9.0), (0.0, 10.0)),
    ]);
    match railed(&s, &rails, RailFit::Scale) {
        Err(e) => {
            let r = refusal(e);
            panic!("refused: {r:?}");
        }
        Ok(b) => {
            clean(&b);
            for i in 0..=50 {
                let t = f64::from(i) / 50.0;
                let u = 1.0 - t;
                let x = u * u * u * -10.0
                    + 3.0 * u * u * t * -5.0
                    + 3.0 * u * t * t * 5.0
                    + t * t * t * 10.0;
                let y = 3.0 * u * u * t * 12.0 + 3.0 * u * t * t * 12.0;
                let d = off_faces(&b, p3(x, y, 0.0), |s| !matches!(s, Surface::Plane(_)));
                assert!(
                    d < 2e-5,
                    "the drawn cubic at t = {t} is {d} off the curved faces"
                );
            }
        }
    }
}

/// `loft_rails_tests.rs::six_rails_around_a_cylinder_make_their_solid_of_revolution`: six rails
/// round a loft between equal circles, all bulging to 15 halfway: the solid of revolution,
/// `4500 pi + 8000`, every rail on the loft.
#[test]
fn six_rails_around_a_cylinder_make_their_solid_of_revolution() {
    let s = sections(&[(0.0, circle(10.0)), (40.0, circle(10.0))]);
    let rails: Vec<Vec<Point3>> = (0..6)
        .map(|k| around(f64::from(k) * PI / 3.0, |z| 10.0 + 5.0 * bulge(z)))
        .collect();
    let b = railed(&s, &rails, RailFit::Scale).unwrap();
    clean(&b);
    let want = 4500.0 * PI + 8000.0;
    assert!(
        close(volume(&b), want, 1e-3),
        "volume {} vs {want}",
        volume(&b)
    );
    for (k, r) in rails.iter().enumerate() {
        let w = worst(&b, r);
        assert!(w < 1e-3, "rail {} is {w} mm off the loft", k + 1);
    }
}

/// `loft_rails_tests.rs::six_rails_carry_a_square_into_a_slot`: a 40 mm square into an 18 x 6
/// slot along six rails (its corners and two sides' middles, each bowing out 3 on the way):
/// the loft passes within 0.01 of every rail, from z = 0 to 40.
#[test]
fn six_rails_carry_a_square_into_a_slot() {
    let slot = polygon(&[(-9.0, -3.0), (9.0, -3.0), (9.0, 3.0), (-9.0, 3.0)]);
    let s = sections(&[(0.0, square(20.0)), (40.0, slot)]);
    let ends = [
        ((20.0, 20.0), (9.0, 3.0)),
        ((-20.0, 20.0), (-9.0, 3.0)),
        ((-20.0, -20.0), (-9.0, -3.0)),
        ((20.0, -20.0), (9.0, -3.0)),
        ((0.0, 20.0), (0.0, 3.0)),
        ((0.0, -20.0), (0.0, -3.0)),
    ];
    let rails: Vec<Vec<Point3>> = ends
        .iter()
        .map(|&((x0, y0), (x1, y1))| {
            (0..=80)
                .map(|i| {
                    let z = f64::from(i) * 0.5;
                    let f = z / 40.0;
                    let (x, y) = (x0 + (x1 - x0) * f, y0 + (y1 - y0) * f);
                    let n = fmath::hypot(x, y);
                    let k = if n > 0.0 { 3.0 * bulge(z) / n } else { 0.0 };
                    p3(x + x * k, y + y * k, z)
                })
                .collect()
        })
        .collect();
    let b = railed(&s, &rails, RailFit::Scale).unwrap();
    clean(&b);
    let (lo, hi) = bbox(&b);
    assert!(
        volume(&b) > 0.0 && lo.z.abs() < 1e-4 && (hi.z - 40.0).abs() < 1e-4,
        "{lo:?} {hi:?}"
    );
    for (k, r) in rails.iter().enumerate() {
        let w = worst(&b, r);
        assert!(w < 0.01, "rail {} is {w} mm off the loft", k + 1);
    }
}

/// `loft_rails_tests.rs::rails_that_run_on_past_the_last_section_meet_it_where_they_cross_it`
/// (#17238): two rails running 5 mm on past the last of three sections meet it where they
/// cross its plane, and the loft ends there: the solid of revolution, `4500 pi + 8000`, as
/// rails that end at it make, z = 0 to 40.
#[test]
fn rails_that_run_on_past_the_last_section_meet_it_where_they_cross_it() {
    let want = 4500.0 * PI + 8000.0;
    let s = sections(&[
        (0.0, circle(10.0)),
        (20.0, circle(15.0)),
        (40.0, circle(10.0)),
    ]);
    let longer = |side: f64| -> Vec<Point3> {
        (0..=90)
            .map(|i| f64::from(i) * 0.5)
            .map(|z| p3(side * (10.0 + 5.0 * bulge(z)), 0.0, z))
            .collect()
    };
    let b = railed(&s, &[longer(1.0), longer(-1.0)], RailFit::Scale).unwrap();
    clean(&b);
    let ending = [
        rail(|z| 10.0 + 5.0 * bulge(z)),
        rail(|z| -10.0 - 5.0 * bulge(z)),
    ];
    let ended = volume(&railed(&s, &ending, RailFit::Scale).unwrap());
    let v = volume(&b);
    assert!(close(v, want, 1e-4), "volume {v} vs {want}");
    assert!(
        close(v, ended, 1e-9),
        "volume {v} vs {ended} with rails ending at the section"
    );
    let (lo, hi) = bbox(&b);
    assert!(
        lo.z.abs() < 1e-4 && (hi.z - 40.0).abs() < 1e-4,
        "{lo:?} {hi:?}"
    );
}

/// `loft_rails_tests.rs::rails_the_loft_cannot_follow_are_refused`: refused, by name: a rail
/// that starts off the first section, one that stops short of the last, two of three rails on
/// one point, seventeen rails and a third rail off a section (the sheet loft's rail up the
/// middle of its lines is the test after).
#[test]
fn rails_the_loft_cannot_follow_are_refused() {
    let s = sections(&[(0.0, circle(10.0)), (40.0, circle(10.0))]);
    let refused = |rails: &[Vec<Point3>]| refusal(railed(&s, rails, RailFit::Scale).unwrap_err());
    let r = refused(&[rail(|_| 12.0)]);
    assert!(matches!(r, LoftRefusal::OffSection { .. }), "{r:?}");
    let short: Vec<Point3> = rail(|_| 10.0).into_iter().filter(|p| p.z <= 30.0).collect();
    let r = refused(&[short]);
    assert!(matches!(r, LoftRefusal::RailCrossing { .. }), "{r:?}");
    let r = refused(&[rail(|_| 10.0), rail(|_| -10.0), rail(|_| 10.0)]);
    assert!(matches!(r, LoftRefusal::RailsMeet { .. }), "{r:?}");
    let many: Vec<Vec<Point3>> = (0..17)
        .map(|k| around(f64::from(k) * TAU / 17.0, |_| 10.0))
        .collect();
    assert_eq!(refused(&many), LoftRefusal::Rails { count: 17 });
    let r = refused(&[
        around(0.0, |_| 10.0),
        around(2.0, |_| 10.0),
        around(4.0, |_| 12.0),
    ]);
    assert!(matches!(r, LoftRefusal::OffSection { .. }), "{r:?}");
}

/// `loft_rails_tests.rs::rails_the_loft_cannot_follow_are_refused`, its last case: a sheet
/// loft between two lines with its one rail up their middles has nothing to scale its stations
/// by: refused.
#[test]
#[ignore = "PF3077: loft_rails_space builds a sheet whose one rail runs up its lines' middles"]
fn a_sheet_loft_whose_rail_runs_up_its_middles_is_refused() {
    let e = sheet(
        &[line_section(0.0), line_section(40.0)],
        &[rail(|_| 0.0)],
        RailFit::Scale,
    )
    .unwrap_err();
    let r = refusal(e);
    assert!(matches!(r, LoftRefusal::Shrinks { .. }), "{r:?}");
}

/// The 20 mm line across X at height `z`, as an open section in its plane.
fn line_section(z: f64) -> CurveSection {
    CurveSection {
        curve: polyline(&[p3(-10.0, 0.0, z), p3(10.0, 0.0, z)]),
        plane: Some((p3(0.0, 0.0, z), UnitVec3::Z)),
    }
}

fn sheet(
    sections: &[CurveSection],
    rails: &[Vec<Point3>],
    fit: RailFit,
) -> Result<Brep, MakeError> {
    let curves: Vec<NurbsCurve<3>> = rails.iter().map(|r| polyline(r)).collect();
    let pts: Vec<Point3> = sections
        .iter()
        .flat_map(|s| {
            let c = &s.curve;
            (0..=16).map(move |i| point_at(c, f64::from(i) / 16.0))
        })
        .collect();
    let tol = tol(pts.iter().chain(rails.iter().flatten()));
    run(|cx| loft_rails_space(sections, &curves, fit, tol, SpaceEnds::Open, cx)).map(|m| m.body)
}

/// `loft_rails_tests.rs::a_sheet_loft_of_lines_follows_its_rail`: a sheet between two 20 mm
/// lines with a rail from one end bulging out by 5: the lines between grow about their
/// middles, `2 (10 + 5 sin)` long; area `800 + 800 / pi`, x from -15 to 15.
#[test]
fn a_sheet_loft_of_lines_follows_its_rail() {
    let r = rail(|z| 10.0 + 5.0 * bulge(z));
    let b = sheet(
        &[line_section(0.0), line_section(40.0)],
        core::slice::from_ref(&r),
        RailFit::Scale,
    )
    .unwrap();
    let w = worst(&b, &r);
    assert!(w < 1e-3, "the rail is {w} mm off the sheet");
    let want = 800.0 + 800.0 / PI;
    let a = measure(&b).area;
    assert!(close(a, want, 1e-3), "area {a} vs {want}");
    let (lo, hi) = bbox(&b);
    assert!(
        (hi.x - 15.0).abs() < 1e-2 && (lo.x + 15.0).abs() < 1e-2,
        "{lo:?} {hi:?}"
    );
}

/// `loft_rails_tests.rs::a_line_section_drawn_in_a_rails_plane_still_takes_the_rail` (#4056): a
/// section of one straight line lies in every plane through it, so the plane it was drawn in
/// (here XZ, the keel rail's plane) says nothing: the sheet follows both rails, from either
/// end, and stays between its two sections. The sheet is Full clean, and its area is the pin's
/// for the same pairing (no closed form): a section here is one curve, paired across by its
/// chord-length parameter, so the stern's corner meets the bow's line 12.556906500 up; the
/// pin, given the bow as two lines split exactly there, gives 3616.43697 from both ends
/// (3660.81689 with the bow as one line, which it pairs piece to piece, the corner to the
/// line's middle: [`the_hull_through_the_apps_route_pairs_as_the_pin_does`]). The sheet is within
/// a tolerance of the rails, and its area within 3e-6 of the pin's: 2.8e-6 over it, and 2.2e-6
/// over it at a tenth of the tolerance.
#[test]
fn a_line_section_drawn_in_a_rails_plane_still_takes_the_rail() {
    let stern = CurveSection {
        curve: polyline(&[
            p3(100.0, 0.0, 0.0),
            p3(100.0, 30.0, 5.0),
            p3(100.0, 40.0, 20.0),
        ]),
        plane: Some((p3(100.0, 0.0, 0.0), UnitVec3::X)),
    };
    let bow = CurveSection {
        curve: polyline(&[Point3::ORIGIN, p3(0.0, 0.0, 20.0)]),
        plane: Some((Point3::ORIGIN, UnitVec3::Y)),
    };
    let keel: Vec<Point3> = (0..=50).map(|i| p3(f64::from(i) * 2.0, 0.0, 0.0)).collect();
    let sheer: Vec<Point3> = (0..=50)
        .map(|i| {
            let x = f64::from(i) * 2.0;
            p3(x, fmath::sin(f64::from(i) * PI / 100.0) * 40.0, 20.0)
        })
        .collect();
    for s in [[stern.clone(), bow.clone()], [bow.clone(), stern.clone()]] {
        let b = sheet(&s, &[keel.clone(), sheer.clone()], RailFit::Scale).unwrap();
        clean(&b);
        let w = worst(&b, keel.iter().chain(&sheer));
        assert!(w < 1e-2, "a rail is {w} mm off the sheet");
        let (lo, hi) = bbox(&b);
        assert!(lo.x > -1e-3 && hi.x < 100.0 + 1e-3, "{lo:?} {hi:?}");
        let a = measure(&b).area;
        assert!(
            close(a, 3616.43697, 3e-6),
            "area {a} vs the pin's 3616.43697"
        );
    }
}

/// The B14 hull of [`a_line_section_drawn_in_a_rails_plane_still_takes_the_rail`] through the
/// app's route, `open_space_curves`, which matches the sections piece to piece: the bow's one
/// line is split at its middle for the stern's corner, as the pin pairs it. The area is the
/// pin's 3660.81689 for the bow as one line, from both ends (scx 3660.82453, 2.1e-6 over;
/// 2.3e-6 over at a tenth of the tolerance).
#[test]
fn the_hull_through_the_apps_route_pairs_as_the_pin_does() {
    use scx_make::loft::{OpenSection, open_space_curves};
    let stern = Section::new(
        plane(p3(100.0, 0.0, 0.0), v3(0.0, 1.0, 0.0), v3(0.0, 0.0, 1.0)),
        vec![
            Segment::line(pt(0.0, 0.0), pt(30.0, 5.0)),
            Segment::line(pt(30.0, 5.0), pt(40.0, 20.0)),
        ],
    );
    let bow = Section::new(
        plane(Point3::ORIGIN, v3(0.0, 0.0, 1.0), v3(1.0, 0.0, 0.0)),
        vec![Segment::line(pt(0.0, 0.0), pt(20.0, 0.0))],
    );
    let keel: Vec<Point3> = (0..=50).map(|i| p3(f64::from(i) * 2.0, 0.0, 0.0)).collect();
    let sheer: Vec<Point3> = (0..=50)
        .map(|i| {
            let x = f64::from(i) * 2.0;
            p3(x, fmath::sin(f64::from(i) * PI / 100.0) * 40.0, 20.0)
        })
        .collect();
    for given in [
        [
            OpenSection::Flat(stern.clone()),
            OpenSection::Flat(bow.clone()),
        ],
        [
            OpenSection::Flat(bow.clone()),
            OpenSection::Flat(stern.clone()),
        ],
    ] {
        let s = run(|cx| open_space_curves(&given, cx)).unwrap();
        let b = sheet(&s, &[keel.clone(), sheer.clone()], RailFit::Scale).unwrap();
        clean(&b);
        let w = worst(&b, keel.iter().chain(&sheer));
        assert!(w < 1e-2, "a rail is {w} mm off the sheet");
        let a = measure(&b).area;
        assert!(
            close(a, 3660.81689, 3e-6),
            "area {a} vs the pin's 3660.81689"
        );
    }
}

/// A straight bow drawn on y = 0 whose rails leave it along +y (a first leg `lead` long) before
/// turning for the stern. The plane through the bow facing as the stern faces (x = 0) holds
/// both rails' first legs: met on it at the bow, their first point, each rail would run along
/// the plane off the bow before it leaves for the stern, out of the slab the stations cut
/// (ld-review-2 G2). Every rail crosses the drawn plane once, so it is kept (`met_planes`); the
/// sheet builds Full clean from either end, the rails on it, with the areas 2951.954 (lead
/// 10) and 2800.680 (lead 1) recorded at this tolerance (2951.980 and 2800.656 at 0.03 of it). The bow drawn on x = 0 has no other plane: refused `InPlane` on
/// the bow up front, as main. The pin meets the rails where they leave x = 0
/// (`polyline_plane_departures`) and gives 2945.36836 and 2795.39510 (given the bow split where
/// scx pairs it, 2938.96072 and 2788.81670, its sheet swinging 1.18 behind the bow).
#[test]
fn rails_leaving_a_straight_bow_along_its_drawn_normal_keep_its_plane() {
    let stern = CurveSection {
        curve: polyline(&[
            p3(100.0, 10.0, 0.0),
            p3(100.0, 30.0, 5.0),
            p3(100.0, 40.0, 20.0),
        ]),
        plane: Some((p3(100.0, 0.0, 0.0), UnitVec3::X)),
    };
    let bow = CurveSection {
        curve: polyline(&[Point3::ORIGIN, p3(0.0, 0.0, 20.0)]),
        plane: Some((Point3::ORIGIN, UnitVec3::Y)),
    };
    let mut drawn_x = bow.clone();
    drawn_x.plane = Some((Point3::ORIGIN, UnitVec3::X));
    for (lead, want) in [(10.0, 2_951.953_519), (1.0, 2_800.679_780)] {
        let keel = vec![p3(0.0, 0.0, 0.0), p3(0.0, lead, 0.0), p3(100.0, 10.0, 0.0)];
        let sheer = vec![
            p3(0.0, 0.0, 20.0),
            p3(0.0, lead, 20.0),
            p3(100.0, 40.0, 20.0),
        ];
        for s in [[stern.clone(), bow.clone()], [bow.clone(), stern.clone()]] {
            let b = sheet(&s, &[keel.clone(), sheer.clone()], RailFit::Scale).unwrap();
            clean(&b);
            let w = worst(&b, keel.iter().chain(&sheer));
            assert!(w < 1e-2, "lead {lead}: a rail is {w} mm off the sheet");
            let a = measure(&b).area;
            assert!(close(a, want, 1e-6), "lead {lead}: area {a} vs {want}");
        }
        let s = [drawn_x.clone(), stern.clone()];
        let e = sheet(&s, &[keel.clone(), sheer.clone()], RailFit::Scale).unwrap_err();
        assert!(
            matches!(
                e,
                MakeError::Loft(LoftError::Refused(LoftRefusal::RailCrossing {
                    at: WireAt::Section(0),
                    fault: RailFault::InPlane,
                    ..
                }))
            ),
            "lead {lead}: {e:?}"
        );
    }
}

/// A straight bow drawn on y = 0, the keel straight, and the sheer flaring forward of the bow,
/// `(0, 0, 20) -> (-f, 5, 20) -> (100, 40, 20)`: it leaves the bow behind the plane x = 0 the
/// stern faces and crosses it again 5 aft (depart-review-1 F3). On that plane the sheer would be
/// met at the bow, the one place on it, as the pin meets it, but its stretch aft then runs
/// behind the plane, which no plane cut of the sheet beside the bow can hold; so the bow keeps
/// its drawn plane, which every rail crosses once (`met_planes`, main's route choice). The sheet builds Full clean
/// from either end, the rails on it, with the areas recorded at this
/// tolerance (2923.615 and 2964.190 at 0.03 of it). The pin keeps x = 0 and swings its
/// sheet behind the bow: 2931.994171 (f 0.5) and 2960.048970 (f 3), either order.
#[test]
fn a_sheer_flaring_forward_of_a_straight_bow_is_met_at_the_bow() {
    let stern = CurveSection {
        curve: polyline(&[
            p3(100.0, 10.0, 0.0),
            p3(100.0, 30.0, 5.0),
            p3(100.0, 40.0, 20.0),
        ]),
        plane: Some((p3(100.0, 0.0, 0.0), UnitVec3::X)),
    };
    let bow = CurveSection {
        curve: polyline(&[Point3::ORIGIN, p3(0.0, 0.0, 20.0)]),
        plane: Some((Point3::ORIGIN, UnitVec3::Y)),
    };
    let keel = vec![p3(0.0, 0.0, 0.0), p3(100.0, 10.0, 0.0)];
    for (f, want) in [(0.5, 2923.586538), (3.0, 2964.241611)] {
        let sheer = vec![p3(0.0, 0.0, 20.0), p3(-f, 5.0, 20.0), p3(100.0, 40.0, 20.0)];
        for (k, s) in [[stern.clone(), bow.clone()], [bow.clone(), stern.clone()]]
            .iter()
            .enumerate()
        {
            let b = sheet(s, &[keel.clone(), sheer.clone()], RailFit::Scale).unwrap();
            clean(&b);
            let w = worst(&b, keel.iter().chain(&sheer));
            assert!(w < 1e-2, "f {f}: a rail is {w} mm off the sheet");
            let a = measure(&b).area;
            assert!(close(a, want, 1e-6), "f {f}, order {k}: area {a} vs {want}");
        }
    }
}

/// The F3 sheer flaring forward of the bow (`a_sheer_flaring_forward_of_a_straight_bow_...`)
/// with a curved bow drawn on x = 0, a quadratic bulging 4 either way in y: its plane is its
/// own, so there is no other plane to meet the sheer on. The sheer is met at the bow, its one
/// place on it, but crosses the bow's plane again before the stern, behind it, where no station
/// can hold it (ld-review-2 G2): refused up front on the bow `Twice`, as main, from either end,
/// not by a skin fit's defect or the station cap after splitting stations.
#[test]
fn a_sheer_flaring_forward_of_a_curved_bow_is_refused_on_the_bow() {
    let stern = CurveSection {
        curve: polyline(&[
            p3(100.0, 10.0, 0.0),
            p3(100.0, 30.0, 5.0),
            p3(100.0, 40.0, 20.0),
        ]),
        plane: Some((p3(100.0, 0.0, 0.0), UnitVec3::X)),
    };
    let keel = vec![p3(0.0, 0.0, 0.0), p3(100.0, 10.0, 0.0)];
    for bulge in [-4.0, 4.0] {
        let bow = CurveSection {
            curve: NurbsCurve::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                vec![[0.0, 0.0, 0.0], [0.0, bulge, 10.0], [0.0, 0.0, 20.0]],
                None,
            )
            .unwrap(),
            plane: Some((Point3::ORIGIN, UnitVec3::X)),
        };
        for f in [0.5, 3.0] {
            let sheer = vec![p3(0.0, 0.0, 20.0), p3(-f, 5.0, 20.0), p3(100.0, 40.0, 20.0)];
            for (s, at) in [
                ([stern.clone(), bow.clone()], 1),
                ([bow.clone(), stern.clone()], 0),
            ] {
                let e = sheet(&s, &[keel.clone(), sheer.clone()], RailFit::Scale).unwrap_err();
                assert!(
                    matches!(
                        e,
                        MakeError::Loft(LoftError::Refused(LoftRefusal::RailCrossing {
                            rail: 1,
                            at: WireAt::Section(k),
                            fault: RailFault::Twice,
                        })) if k == at
                    ),
                    "bulge {bulge} f {f}: {e:?}"
                );
            }
        }
    }
}

/// The B14 hull with a curved bow drawn on y = 0, the keel's plane: a quadratic bulging `f`
/// tolerances in x. Its plane is its own, and the keel lies in it all along, so the keel is
/// met at the end of that run on the bow, its first point (PF3556); main refused it
/// (`InPlane`). The sheet is Full clean from either end, the rails on it, between its sections.
/// The pin, given the bow split where scx pairs it (at 0.627845 of its parameter), gives
/// 3610.38068 at 2 tolerances and 3609.57404 (stern first) / 3609.56883 (bow first) at 10: scx
/// is within 2.2e-6 of each. At 1.01 the pin's split halves lie within its tolerance of a line,
/// so it turns their plane; there is no like-for-like figure.
#[test]
fn a_curved_bow_drawn_in_the_keels_plane_meets_the_keel_at_its_start() {
    let stern = CurveSection {
        curve: polyline(&[
            p3(100.0, 0.0, 0.0),
            p3(100.0, 30.0, 5.0),
            p3(100.0, 40.0, 20.0),
        ]),
        plane: Some((p3(100.0, 0.0, 0.0), UnitVec3::X)),
    };
    let keel: Vec<Point3> = (0..=50).map(|i| p3(f64::from(i) * 2.0, 0.0, 0.0)).collect();
    let sheer: Vec<Point3> = (0..=50)
        .map(|i| {
            let x = f64::from(i) * 2.0;
            p3(x, fmath::sin(f64::from(i) * PI / 100.0) * 40.0, 20.0)
        })
        .collect();
    let rails = [keel.clone(), sheer.clone()];
    let t = tol(keel.iter().chain(&sheer));
    for (f, pin) in [
        (1.01, None),
        (2.0, Some([3610.38068; 2])),
        (10.0, Some([3609.57404, 3609.56883])),
    ] {
        let off = f * t.length().mm();
        let bow = CurveSection {
            curve: NurbsCurve::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                vec![[0.0, 0.0, 0.0], [off, 0.0, 10.0], [0.0, 0.0, 20.0]],
                None,
            )
            .unwrap(),
            plane: Some((Point3::ORIGIN, UnitVec3::Y)),
        };
        for (k, s) in [[stern.clone(), bow.clone()], [bow.clone(), stern.clone()]]
            .iter()
            .enumerate()
        {
            let b = sheet(s, &rails, RailFit::Scale).unwrap();
            clean(&b);
            let w = worst(&b, keel.iter().chain(&sheer));
            assert!(w < 1e-2, "f {f}: a rail is {w} mm off the sheet");
            let (lo, hi) = bbox(&b);
            assert!(lo.x > -1e-3 && hi.x < 100.0 + 1e-3, "f {f}: {lo:?} {hi:?}");
            if let Some(pin) = pin {
                let a = measure(&b).area;
                assert!(
                    close(a, pin[k], 3e-6),
                    "f {f}: area {a} vs the pin's {}",
                    pin[k]
                );
            }
        }
    }
}

/// The arc as a clamped rational quadratic of two spans, from angle 0 by `sweep` at radius
/// 10 on the plane `z`.
fn arc_curve(sweep: f64, z: f64) -> NurbsCurve<3> {
    let h = sweep / 2.0;
    let w = fmath::cos(h / 2.0);
    let at = |a: f64, r: f64| {
        let (s, c) = fmath::sin_cos(a);
        [r * c, r * s, z]
    };
    let mid = 10.0 / w;
    let pts = vec![
        at(0.0, 10.0),
        at(h / 2.0, mid),
        at(h, 10.0),
        at(1.5 * h, mid),
        at(sweep, 10.0),
    ];
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap(),
        pts,
        Some(vec![1.0, w, 1.0, w, 1.0]),
    )
    .unwrap()
}

fn line_curve(a: (f64, f64), b: (f64, f64), z: f64) -> NurbsCurve<3> {
    polyline(&[p3(a.0, a.1, z), p3(b.0, b.1, z)])
}

/// The point at fraction `f` of `c`'s domain.
fn point_at(c: &NurbsCurve<3>, f: f64) -> Point3 {
    let d = c.domain();
    let u = d.min() + (d.max() - d.min()) * f;
    Point3::from_array(c.point(u, Approach::Above).unwrap())
}

/// `loft_rails.rs::unified_curves_are_the_curves_they_were`: sections' curves brought to one
/// form per column (`unify_columns`, SolidCraft's `unified`): each unified curve is the curve it
/// was, point for point along its parameter, and the curves of a column share their knots
/// (arc against line, line against line; a quarter arc against a third-of-a-turn arc).
#[test]
fn unified_curves_are_the_curves_they_were() {
    let third = 2.0 * PI / 3.0;
    let (s3, c3) = fmath::sin_cos(third);
    let (s4, c4) = fmath::sin_cos(PI / 2.0);
    let cases: Vec<Vec<Vec<NurbsCurve<3>>>> = vec![
        vec![
            vec![
                arc_curve(PI, 0.0),
                line_curve((-20.0, -10.0), (20.0, -10.0), 40.0),
            ],
            vec![
                line_curve((-10.0, 0.0), (10.0, 0.0), 0.0),
                line_curve((20.0, -10.0), (20.0, 10.0), 40.0),
            ],
        ],
        vec![
            vec![arc_curve(PI / 2.0, 0.0), arc_curve(third, 40.0)],
            vec![
                line_curve((10.0 * c4, 10.0 * s4), (0.0, 0.0), 0.0),
                line_curve((10.0 * c3, 10.0 * s3), (0.0, 0.0), 40.0),
            ],
            vec![
                line_curve((0.0, 0.0), (10.0, 0.0), 0.0),
                line_curve((0.0, 0.0), (10.0, 0.0), 40.0),
            ],
        ],
    ];
    for columns in &cases {
        let out = unify_columns(columns).unwrap();
        for (given, unified) in columns.iter().zip(&out) {
            for (c, d) in given.iter().zip(unified) {
                for k in 0..=100 {
                    let f = f64::from(k) / 100.0;
                    let (p, q) = (point_at(c, f), point_at(d, f));
                    assert!(p.distance(q) < 1e-9, "at {f}: {p:?} vs {q:?}");
                }
            }
            for d in unified {
                assert_eq!(d.knots(), unified[0].knots(), "one knot vector per column");
            }
        }
    }
}

/// PF3557 (loft-review-1 R2): the bow of [`a_line_section_drawn_in_a_rails_plane_still_takes_the_rail`]
/// drawn as a quadratic whose middle control point stands `f` of the tolerance off its chord in
/// x, so it is straight only within the tolerance. It takes the plane through its chord (x = 0,
/// holding its ends and the rails' first points exactly), not through its middle: for a bow out
/// past the rails' ends (-x) that plane stood a third of the bow past them, the keel stopped
/// short of it, and the loft was refused `RailCrossing Short` (the pin builds it). Both ways and
/// both orders, in the plain frame, far from the origin and turned off every axis, the sheet
/// builds Full clean with the rails and the bow on it; it reaches no further forward than the
/// bow itself (half its middle control point's offset; the box is padded by 1e-5), and its area
/// moves from the straight bow's (`f` 0) by the same amount either way, in proportion to the
/// offset: the sheet is continuous through the straight bow, as the pin's is (+-0.0588 at f 0.5
/// on its own pairing; scx +-0.0541). Main keeps the drawn plane for the -x bow (the slab rule)
/// and builds a sheet 5.85 smaller at any -x offset, 3610.585 at f 0.1 against 3616.435 at 0.
#[test]
fn a_nearly_straight_bow_bulging_past_the_rails_ends_takes_the_plane_through_its_chord() {
    use scx_num::frame::Frame;
    let frames = [
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        Frame::new(p3(137.0, 251.0, -93.0), Vec3::Z, Vec3::X).unwrap(),
        Frame::new(
            p3(137.0, 251.0, -93.0),
            Vec3::new(-0.3, 0.7, 0.2),
            Vec3::new(1.0, 1.0, 0.0),
        )
        .unwrap(),
    ];
    let keel: Vec<Point3> = (0..=50).map(|i| p3(f64::from(i) * 2.0, 0.0, 0.0)).collect();
    let sheer: Vec<Point3> = (0..=50)
        .map(|i| {
            let x = f64::from(i) * 2.0;
            p3(x, fmath::sin(f64::from(i) * PI / 100.0) * 40.0, 20.0)
        })
        .collect();
    let stern = [
        p3(100.0, 0.0, 0.0),
        p3(100.0, 30.0, 5.0),
        p3(100.0, 40.0, 20.0),
    ];
    let mut plain = Vec::new();
    for (k, fr) in frames.iter().enumerate() {
        let w = |p: &Point3| fr.to_world(*p);
        let unit = |v: Vec3| fr.dir_to_world(v).normalized().unwrap();
        let rails: Vec<Vec<Point3>> = [&keel, &sheer]
            .into_iter()
            .map(|r| r.iter().map(w).collect())
            .collect();
        let stern = CurveSection {
            curve: polyline(&stern.iter().map(w).collect::<Vec<_>>()),
            plane: Some((w(&stern[0]), unit(Vec3::X))),
        };
        // The tolerance `sheet` sets here (the bow's bulge only widens it).
        let t = tol(rails.iter().flatten()).length().mm();
        let mut moved = Vec::new();
        for f in [0.0, 0.5, 0.99] {
            let mut areas = Vec::new();
            for sign in [1.0, -1.0] {
                let off = sign * f * t;
                let ctrl = [p3(0.0, 0.0, 0.0), p3(off, 0.0, 10.0), p3(0.0, 0.0, 20.0)];
                let bow = CurveSection {
                    curve: NurbsCurve::new(
                        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                        ctrl.iter()
                            .map(|p| {
                                let q = w(p);
                                [q.x, q.y, q.z]
                            })
                            .collect(),
                        None,
                    )
                    .unwrap(),
                    plane: Some((w(&Point3::ORIGIN), unit(Vec3::Y))),
                };
                let on_bow: Vec<Point3> = (0..=16)
                    .map(|i| point_at(&bow.curve, f64::from(i) / 16.0))
                    .collect();
                for s in [[stern.clone(), bow.clone()], [bow.clone(), stern.clone()]] {
                    let b = sheet(&s, &rails, RailFit::Scale).unwrap();
                    clean(&b);
                    let d = worst(&b, rails.iter().flatten());
                    assert!(d < 1e-2, "{k} f {f} {sign}: a rail is {d} mm off the sheet");
                    let d = worst(&b, &on_bow);
                    assert!(
                        d < 1e-6,
                        "{k} f {f} {sign}: the bow is {d} mm off the sheet"
                    );
                    if k < 2 {
                        let o = fr.to_world(Point3::ORIGIN);
                        let (lo, hi) = bbox(&b);
                        let (lo, hi) = (lo.x - o.x, hi.x - o.x);
                        let reach = (off / 2.0).min(0.0);
                        assert!(
                            lo <= reach && lo > reach - 1.1e-5 && (hi - 100.0).abs() < 1.1e-5,
                            "{k} f {f} {sign}: x from {lo} to {hi}"
                        );
                    }
                    areas.push(measure(&b).area);
                }
            }
            // Each order gives the same sheet.
            let (up, down) = (areas[0], areas[2]);
            assert!(
                close(up, areas[1], 1e-9) && close(down, areas[3], 1e-9),
                "{k} {areas:?}"
            );
            moved.push((up, down));
        }
        // The two ways move the area about the straight bow's by the same amount, in
        // proportion to the offset (f 0.5 and 0.99).
        let (mid, _) = moved[0];
        let (half, most) = (moved[1], moved[2]);
        for (f, (up, down)) in [(0.5, half), (0.99, most)] {
            let (dup, ddown) = (up - mid, down - mid);
            assert!(
                dup < 0.0 && ddown > 0.0 && (dup + ddown).abs() < 1e-3 * ddown,
                "{k} f {f}: {dup} and {ddown} about {mid}"
            );
        }
        let ratio = (most.1 - mid) / (half.1 - mid);
        assert!((ratio - 1.98).abs() < 2e-2, "{k}: {ratio}");
        // The same sheet in every frame: the straight bow's area, and the move per mm of
        // offset. The loft's tolerance (and with it the offset) follows the box round the
        // points, which turning changes, and the sheet fits to it: 2.2e-6 off at f 0 turned.
        let slope = (half.1 - half.0) / t;
        if let Some(&(m, sl)) = plain.first() {
            assert!(close(mid, m, 5e-6), "{k}: {mid} vs plain {m}");
            assert!(close(slope, sl, 1e-2), "{k}: {slope} vs plain {sl}");
        } else {
            plain.push((mid, slope));
        }
    }
}

/// PF3557 (loft-chord-review-1 F1, PF4217): the hull's bow drawn as a quadratic bulging `f`
/// of the tolerance toward the stern (+x), so it is straight only within the tolerance, with a
/// third rail drawn from the bow's point at `u` of its parameter (x = 2 u (1 - u) of the
/// offset) to the stern's corner, bending out 8 mm in y on the way. The chord's plane (x = 0)
/// stands behind that rail's start, which never crosses it (refused `StationFolds`), so the
/// plane moves along its normal to the rail's foot on the bow (its start), the deepest such
/// foot on the loft's side; the keel and the sheer, met at the bow's ends, lie behind it and
/// cross it.
/// Both orders build the same sheet with the rails and the bow on it, reaching no further
/// forward than the bow's ends, its area within 0.01% of the straight bow's (4939.440,
/// 4194.567, 3777.989 at `u` 0.15, 0.3, 0.5). Until PF7185 the stations leaned with the bow's
/// bulge, by up to 0.0061 mm, and every area was farther from the straight bow's (4939.066 and
/// 4938.706 at `u` 0.15). Before PF3557, main (the plane through the bow's centroid)
/// builds 4939.025 and 4938.643 at `u` 0.15 (f 0.5, 0.99), refuses `u` 0.3 and `u` 0.5 at f
/// 0.99, and at `u` 0.5, f 0.5 builds a sheet reaching 0.31 mm forward of the bow, 3795.382
/// (PF4217); the pin of 12-06 built 4724.054 and 4723.750 at `u` 0.15 on its own pairing and
/// refused the rest ("a guide rail that does not reach a station's plane"). The pin of PF7185
/// (6fc7c8262c) refuses all six.
#[test]
fn a_rail_meeting_a_nearly_straight_bow_inside_its_bulge_moves_the_plane_to_it() {
    let keel: Vec<Point3> = (0..=50).map(|i| p3(f64::from(i) * 2.0, 0.0, 0.0)).collect();
    let sheer: Vec<Point3> = (0..=50)
        .map(|i| {
            let x = f64::from(i) * 2.0;
            p3(x, fmath::sin(f64::from(i) * PI / 100.0) * 40.0, 20.0)
        })
        .collect();
    let stern = CurveSection {
        curve: polyline(&[
            p3(100.0, 0.0, 0.0),
            p3(100.0, 30.0, 5.0),
            p3(100.0, 40.0, 20.0),
        ]),
        plane: Some((p3(100.0, 0.0, 0.0), UnitVec3::X)),
    };
    let t = tol(keel.iter().chain(&sheer)).length().mm();
    let cases = [
        (0.5, 0.15, 4_939.239_939),
        (0.5, 0.3, 4_194.414_937),
        (0.5, 0.5, 3_777.910_636),
        (0.99, 0.15, 4_939.043_675),
        (0.99, 0.3, 4_194.287_371),
        (0.99, 0.5, 3_777.824_952),
    ];
    for (f, u, want) in cases {
        let off = f * t;
        let bow = CurveSection {
            curve: NurbsCurve::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                vec![[0.0, 0.0, 0.0], [off, 0.0, 10.0], [0.0, 0.0, 20.0]],
                None,
            )
            .unwrap(),
            plane: Some((Point3::ORIGIN, UnitVec3::Y)),
        };
        let start = point_at(&bow.curve, u);
        let corner = p3(100.0, 30.0, 5.0);
        let third: Vec<Point3> = (0..=50)
            .map(|i| {
                let s = f64::from(i) / 50.0;
                start + (corner - start) * s + Vec3::new(0.0, 8.0 * fmath::sin(s * PI), 0.0)
            })
            .collect();
        let rails = vec![keel.clone(), third, sheer.clone()];
        let on_bow: Vec<Point3> = (0..=16)
            .map(|i| point_at(&bow.curve, f64::from(i) / 16.0))
            .collect();
        let mut areas = Vec::new();
        for s in [[stern.clone(), bow.clone()], [bow.clone(), stern.clone()]] {
            let b = sheet(&s, &rails, RailFit::Scale).unwrap();
            clean(&b);
            let d = worst(&b, rails.iter().flatten());
            assert!(d < 1e-2, "f {f} u {u}: a rail is {d} mm off the sheet");
            let d = worst(&b, &on_bow);
            assert!(d < 1e-6, "f {f} u {u}: the bow is {d} mm off the sheet");
            let (lo, hi) = bbox(&b);
            assert!(
                lo.x > -1.1e-5 && (hi.x - 100.0).abs() < 1.1e-5,
                "f {f} u {u}: x from {} to {}",
                lo.x,
                hi.x
            );
            areas.push(measure(&b).area);
        }
        assert!(close(areas[0], areas[1], 1e-9), "f {f} u {u}: {areas:?}");
        assert!(
            close(areas[0], want, 1e-6),
            "f {f} u {u}: {areas:?} against {want}"
        );
    }
}

/// PF3557 (loft-chord-review-2 F1): a rail ending off a straight bow toward the loft, still
/// within the reach, does not move the bow's plane off the bow. The hull with a keel leaving
/// the bow's foot at a shallow angle (`x = 100 s^k`, `y = 20 sin(pi s)`: 58, 9 and 2 degrees
/// off the plane at `k` 1, 1.6 and 2; `k` 0 the flat keel) and the sheer starting `g` of the
/// tolerance aft of the bow's top, the bow a true line (`f` 0) or a quadratic bulging `f` 0.5
/// of the tolerance aft. The sheer's foot on the bow is its top, on the chord, so the plane
/// stays where main has it. Moved to the sheer's start (the round-1 fix), the
/// keel crossed it about `g` tol over the sine of its angle off the bow, past the reach:
/// refused `OffSection` at `g` 0.3 from `k` 1.6 and at `g` 0.9 at every `k`, and the flat keel
/// with the sheer 0.99 tol aft `RailCrossing`. Every case builds main's sheet, both orders
/// the same, with the rails within the reach of it and the bow on it.
/// (At `g` 0.3 and `k` 1 the area is 0.0106 smaller than main's was: the sheet's sides are measured
/// against the rails themselves since PF10626, which asks for other stations.)
#[test]
fn a_rail_ending_off_a_straight_bow_toward_the_loft_keeps_the_plane_on_the_bow() {
    let stern = CurveSection {
        curve: polyline(&[
            p3(100.0, 0.0, 0.0),
            p3(100.0, 30.0, 5.0),
            p3(100.0, 40.0, 20.0),
        ]),
        plane: Some((p3(100.0, 0.0, 0.0), UnitVec3::X)),
    };
    // The hull's tolerance (1e-4 of its box's diagonal, as `sheet` sets it to within 1e-7).
    let t = fmath::hypot(fmath::hypot(100.0, 40.0), 20.0) * 1e-4;
    let bow = |f: f64| CurveSection {
        curve: NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![[0.0, 0.0, 0.0], [f * t, 0.0, 10.0], [0.0, 0.0, 20.0]],
            None,
        )
        .unwrap(),
        plane: Some((Point3::ORIGIN, UnitVec3::Y)),
    };
    let keel = |k: f64| -> Vec<Point3> {
        (0..=50)
            .map(|i| {
                let s = f64::from(i) / 50.0;
                p3(100.0 * fmath::powf(s, k), 20.0 * fmath::sin(PI * s), 0.0)
            })
            .collect()
    };
    let flat: Vec<Point3> = (0..=50).map(|i| p3(f64::from(i) * 2.0, 0.0, 0.0)).collect();
    let sheer = |g: f64| -> Vec<Point3> {
        let a = g * t;
        (0..=50)
            .map(|i| {
                let s = f64::from(i) / 50.0;
                p3(
                    a + (100.0 * s - a) * s,
                    40.0 * fmath::sin(s * PI / 2.0),
                    20.0,
                )
            })
            .collect()
    };
    // (f, g, keel k (0 flat), the area recorded at this tolerance)
    let cases = [
        (0.0, 0.3, 1.0, 3_249.450_228),
        (0.0, 0.3, 1.6, 3_358.488_394),
        (0.0, 0.3, 2.0, 3_449.034_722),
        (0.0, 0.9, 1.0, 3_249.446_824),
        (0.0, 0.9, 1.6, 3_358.484_296),
        (0.0, 0.9, 2.0, 3_449.037_723),
        (0.5, 0.3, 1.0, 3_249.401_986),
        (0.5, 0.3, 1.6, 3_358.444_330),
        (0.5, 0.3, 2.0, 3_448.994_638),
        (0.5, 0.9, 1.0, 3_249.398_684),
        (0.5, 0.9, 1.6, 3_358.440_316),
        (0.5, 0.9, 2.0, 3_448.997_723),
        (0.0, 0.99, 0.0, 4_166.367_926),
        (0.5, 0.99, 0.0, 4_166.324_515),
    ];
    for (f, g, k, want) in cases {
        let bow = bow(f);
        let keel = if k == 0.0 { flat.clone() } else { keel(k) };
        let rails = vec![keel, sheer(g)];
        let on_bow: Vec<Point3> = (0..=16)
            .map(|i| point_at(&bow.curve, f64::from(i) / 16.0))
            .collect();
        let mut areas = Vec::new();
        for s in [[stern.clone(), bow.clone()], [bow.clone(), stern.clone()]] {
            let b = sheet(&s, &rails, RailFit::Scale)
                .unwrap_or_else(|e| panic!("f {f} g {g} k {k}: {e:?}"));
            clean(&b);
            let d = worst(&b, rails.iter().flatten());
            assert!(d <= t, "f {f} g {g} k {k}: a rail is {d} mm off the sheet");
            let d = worst(&b, &on_bow);
            assert!(
                d < 1e-6,
                "f {f} g {g} k {k}: the bow is {d} mm off the sheet"
            );
            areas.push(measure(&b).area);
        }
        assert!(
            close(areas[0], areas[1], 1e-9),
            "f {f} g {g} k {k}: {areas:?}"
        );
        assert!(
            close(areas[0], want, 1e-6),
            "f {f} g {g} k {k}: {areas:?} against {want}"
        );
    }
}

/// Either side of the tolerance a loft's first station is asked for at (PF7529): squares of
/// half-side 5, 7 and 5 at `z = 0`, `10` and `40`, a straight rail from middle to middle of their
/// sides at `x < 0` and at `x > 0`, 10.2 long below the middle square and 30.1 above it. The plain
/// loft runs 1.3 to 1.5 off them. At 1.5 it is the loft, on its three wires and at its own
/// parameters; at 1.3 there are stations, and every wire is at its way along the rails. On both
/// sides the loft holds the squares and is within the tolerance of the rails, and so are the walls
/// at `y` that no rail touches, whose middles run as the rails do, the squares being scaled about
/// their middles.
#[test]
fn a_loft_either_side_of_its_first_station_holds_its_sections_and_far_walls() {
    let drawn = [(0.0, 5.0), (10.0, 7.0), (40.0, 5.0)];
    let s = sections(&drawn.map(|(z, h)| (z, square(h))));
    let rails: Vec<Vec<Point3>> = [-1.0, 1.0]
        .map(|x| drawn.iter().map(|&(z, h)| p3(x * h, 0.0, z)).collect())
        .to_vec();
    let curves: Vec<NurbsCurve<3>> = rails.iter().map(|r| polyline(r)).collect();
    let unrailed = volume(&plain(&s));
    for (tol, stations) in [(1.5, false), (1.3, true)] {
        let within = Accuracy::new(Length::from_mm(tol)).unwrap();
        let made = run(|cx| {
            loft_rails(
                &s,
                &Loft::new(LoftRules::as_saved()),
                &curves,
                RailFit::Scale,
                within,
                cx,
            )
        })
        .unwrap();
        let wires = made.faces.certificate.wires;
        assert_eq!(wires > 3, stations, "{tol}: {wires} wires");
        let b = made.body;
        clean(&b);
        let v = volume(&b);
        assert_eq!(
            close(v, unrailed, 1e-12),
            !stations,
            "{tol}: {v} {unrailed}"
        );
        let w = worst(&b, &section_points(&s));
        assert!(w < 1e-9, "{tol}: a section is {w} off");
        for w in drawn.windows(2) {
            let [(z0, h0), (z1, h1)] = [w[0], w[1]];
            for i in 0..=16 {
                let f = f64::from(i) / 16.0;
                let (z, h) = (z0 + (z1 - z0) * f, h0 + (h1 - h0) * f);
                for q in [p3(h, 0.0, z), p3(-h, 0.0, z), p3(0.0, h, z), p3(0.0, -h, z)] {
                    let d = off(&b, q);
                    assert!(d <= tol, "{tol}: {q:?} is {d} off");
                }
            }
        }
    }
}

/// Four level squares about (`x`, `y`) at the heights `rise (k/3)^3`, 10 mm half-side at the
/// lowest, each corner 10 mm from the corner below: heights and half-sides.
fn dish(rise: f64) -> Vec<(f64, f64)> {
    let mut out: Vec<(f64, f64)> = vec![(0.0, 10.0)];
    for k in 1..4 {
        let v = f64::from(k) / 3.0;
        let z = rise * v * v * v;
        let (z0, h0) = out[out.len() - 1];
        let dz = z - z0;
        out.push((z, h0 + ((100.0 - dz * dz) / 2.0).sqrt()));
    }
    out
}

/// `dish`'s sections about (`c`, `c`), by their sides and as one NURBS curve each, and `n`
/// rails, polylines up its corners.
fn dish_operands(
    dish: &[(f64, f64)],
    c: f64,
    n: usize,
) -> (Vec<Section>, Vec<CurveSection>, Vec<Vec<Point3>>) {
    let corners = [(-1.0, -1.0), (1.0, 1.0), (1.0, -1.0), (-1.0, 1.0)];
    let sides = dish
        .iter()
        .map(|&(z, h)| {
            Section::new(
                plane(p3(c, c, z), v3(1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0)),
                square(h),
            )
        })
        .collect();
    let curves = dish
        .iter()
        .map(|&(z, h)| CurveSection {
            curve: polyline(
                &[(-h, -h), (h, -h), (h, h), (-h, h), (-h, -h)].map(|(x, y)| p3(c + x, c + y, z)),
            ),
            plane: Some((p3(c, c, z), UnitVec3::Z)),
        })
        .collect();
    let rails = corners[..n]
        .iter()
        .map(|&(x, y)| {
            dish.iter()
                .map(|&(z, h)| p3(c + x * h, c + y * h, z))
                .collect()
        })
        .collect();
    (sides, curves, rails)
}

/// The rails' nodes a solid on rails reports are places of its own walls (PF7735): each lies in a
/// wall, whose point there is within `tol` of the rail at the node's `t`. With two rails or more
/// one of them stands off the skin's seam.
fn assert_nodes(made: &Made<SpaceLoft>, rails: &[NurbsCurve<3>], tol: f64, what: &str) {
    let SpaceSkin::Solid { walls, .. } = &made.faces.skin else {
        panic!("{what}: no solid");
    };
    let boxes: Vec<_> = walls
        .iter()
        .map(|&w| {
            let f = made.body.face(w).unwrap();
            (f, f.uv_box().unwrap())
        })
        .collect();
    let ends = boxes.iter().fold([f64::MAX, f64::MIN], |[lo, hi], (_, b)| {
        [lo.min(b.x_min()), hi.max(b.x_max())]
    });
    let mut met = vec![false; rails.len()];
    let mut inside = false;
    for s in &made.faces.certificate.spans {
        met[s.rail] = true;
        for n in &s.nodes {
            let on: Vec<_> = boxes
                .iter()
                .filter(|(_, b)| {
                    (b.x_min() - 1e-12..=b.x_max() + 1e-12).contains(&n.uv.x)
                        && (b.y_min() - 1e-12..=b.y_max() + 1e-12).contains(&n.uv.y)
                })
                .collect();
            assert!(!on.is_empty(), "{what}: {n:?} is in no wall");
            let q = Point3::from_array(rails[s.rail].point(n.t, Approach::Above).unwrap());
            for (f, _) in on {
                let d = f.surface().point(n.uv).distance(q);
                assert!(d <= tol, "{what}: {n:?} is {d} off rail {}", s.rail);
            }
            inside |= n.uv.x > ends[0] + 1e-3 && n.uv.x < ends[1] - 1e-3;
        }
    }
    assert!(met.iter().all(|&m| m), "{what}: a rail with no span");
    assert!(inside || rails.len() < 2, "{what}: every rail on the seam");
}

/// Full finds nothing in `b` and leaves nothing undecided, its proofs made either way.
fn assert_full(b: &Brep, what: &str) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let doc = Document::default();
        let set = Settings::new().with_proofs(proofs);
        let found = scx_check::check(
            b,
            &mut Cx::new(&doc, &set, &mut Scratch::new(), &Stop::new(), &NoTrace),
            scx_check::Scope::Full,
        )
        .unwrap();
        assert!(
            found.list.is_empty(),
            "{what}, {proofs:?}: {:?}",
            found.list
        );
        assert!(
            found.undecided.is_empty(),
            "{what}, {proofs:?}: {:?}",
            found.undecided
        );
    }
}

/// PF7396 and PF7529: a shallow dish whose middle rises as `v^3` stands still at its first
/// section (at its last, the sections given top first), so the loft has no direction of its own
/// there: at the low rises it was refused `Shrinks` for a step of `rise 1e-12`. The section takes
/// the way of its neighbour. At rise 5 it was built, but its corner edges, straight along the
/// rails, started with no speed (as `v^3`), and Full said so.
/// With a rail up each corner every station is a level square with its corners on the rails, so
/// the solid is three frustums stacked, `dz (A + B + (A B)^(1/2)) / 3` each; one rail up a corner
/// sizes the same squares about the same middle. The rails turn at the two rims between them, and
/// so do the walls, each cut into three faces there (PF10626; one smooth wall a side before, the
/// rims rounded within the loft's tolerance and the volume held to a five-hundredth).
///
/// PF7735: either order of the sections gives the solid, one curve per section too, whose walls
/// face as the curves run: given top first they were refused `InsideOut`. Solidcore builds the
/// one-curve form top first on 1, 2 and 4 rails, and refuses it bottom first on one rail at the
/// low rises (docs/12 `loft-on-one-rail-refused-from-its-level-end`).
#[test]
fn rails_carry_a_dish_whose_middle_starts_level() {
    for rise in [0.5, 0.9, 5.0] {
        let up = dish(rise);
        let truth: f64 = up
            .windows(2)
            .map(|w| {
                let ((z0, a), (z1, b)) = (w[0], w[1]);
                (z1 - z0) / 3.0 * 4.0 * (a * a + a * b + b * b)
            })
            .sum();
        let down: Vec<(f64, f64)> = up.iter().rev().copied().collect();
        for (way, d, c, n) in [
            ("up", &up, 0.0, 4),
            ("up on one rail", &up, 0.0, 1),
            ("up on two rails", &up, 0.0, 2),
            ("down", &down, 0.0, 4),
            ("down on one rail", &down, 0.0, 1),
            ("down on two rails", &down, 0.0, 2),
            ("away", &up, 1000.0, 4),
        ] {
            let (sides, curves, rails) = dish_operands(d, c, n);
            let tol = tol(rails.iter().flatten()).length().mm();
            let bodies = [railed(&sides, &rails, RailFit::Scale), {
                let guides: Vec<NurbsCurve<3>> = rails.iter().map(|r| polyline(r)).collect();
                let tol = Accuracy::new(Length::from_mm(tol)).unwrap();
                run(|cx| {
                    loft_rails_space(&curves, &guides, RailFit::Scale, tol, SpaceEnds::Capped, cx)
                })
                .map(|m| {
                    assert_nodes(
                        &m,
                        &guides,
                        tol.length().mm(),
                        &format!("rise {rise} {way}"),
                    );
                    m.body
                })
            }];
            for (drawn, b) in ["sides", "one curve"].into_iter().zip(bodies) {
                let tag = format!("rise {rise} {way}, {drawn}");
                let b = b.unwrap_or_else(|e| panic!("{tag}: {e:?}"));
                assert_full(&b, &tag);
                assert_eq!(b.faces().count(), 14, "{tag}");
                let v = volume(&b);
                assert!(close(v, truth, 1e-9), "{tag}: volume {v} for {truth}");
                let w = worst(&b, rails.iter().flatten());
                assert!(w <= tol, "{tag}: a rail is {w} off");
            }
        }
    }
}

/// The same dish at the rises where a rim is too slight for the tolerance to show: its walls run
/// smooth through a rim whose rails turn by an angle `a`, ten either side of it, with `10 a / 8`
/// within the tolerance, and are cut at the other. The rails are held within the tolerance, and the
/// volume is the three frustums' but for the tolerance over the walls.
#[test]
fn a_dish_too_shallow_to_crease_at_a_rim_runs_smooth_there() {
    for (rise, faces) in [(0.05, 6), (0.1, 6), (0.2, 10), (0.4, 14)] {
        let d = dish(rise);
        let truth: f64 = d
            .windows(2)
            .map(|w| {
                let ((z0, a), (z1, b)) = (w[0], w[1]);
                (z1 - z0) / 3.0 * 4.0 * (a * a + a * b + b * b)
            })
            .sum();
        let lean = |k: usize| fmath::asin((d[k + 1].0 - d[k].0) / 10.0);
        for n in [4, 1] {
            let (sides, _, rails) = dish_operands(&d, 0.0, n);
            let tol = tol(section_points(&sides).iter().chain(rails.iter().flatten()));
            let tol = tol.length().mm();
            let cut = (0..2)
                .filter(|&k| 10.0 * (lean(k + 1) - lean(k)) / 8.0 > tol)
                .count();
            let tag = format!("rise {rise}, {n} rails");
            assert_eq!(6 + 4 * cut, faces, "{tag}");
            let b =
                railed(&sides, &rails, RailFit::Scale).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            assert_full(&b, &tag);
            assert_eq!(b.faces().count(), faces, "{tag}");
            let w = worst(&b, rails.iter().flatten());
            assert!(w <= tol, "{tag}: a rail is {w} off");
            let v = volume(&b);
            // the tolerance over the walls, which run all but level; exact where both rims are cut
            let over = 4.0 * (d[3].1 * d[3].1 - d[0].1 * d[0].1);
            let near = if cut == 2 { 1e-9 * truth } else { tol * over };
            assert!((v - truth).abs() <= near, "{tag}: volume {v} for {truth}");
        }
    }
}

/// PF7396's controls: sections sharing one middle have no direction anywhere, and a loft that
/// starts level and then turns back below its first section has no way to run: both stay
/// refused, with a rail up each corner.
#[test]
fn a_loft_that_goes_nowhere_or_turns_back_is_still_refused() {
    let corners = [(-1.0, -1.0), (1.0, 1.0), (1.0, -1.0), (-1.0, 1.0)];
    let turned = |k: u32| {
        let (sin, cos) = fmath::sin_cos(0.3 * f64::from(k));
        v3(0.0, cos, sin)
    };
    let fan: Vec<Section> = (0..3)
        .map(|k| {
            Section::new(
                plane(p3(0.0, 0.0, 0.0), v3(1.0, 0.0, 0.0), turned(k)),
                square(10.0),
            )
        })
        .collect();
    let rails: Vec<Vec<Point3>> = corners
        .iter()
        .map(|&(x, y)| {
            (0..3)
                .map(|k| p3(10.0 * x, 0.0, 0.0) + turned(k) * (10.0 * y))
                .collect()
        })
        .collect();
    let r = refusal(railed(&fan, &rails, RailFit::Scale).unwrap_err());
    assert!(matches!(r, LoftRefusal::StepInPlane), "{r:?}");
    let mut back = dish(0.5);
    back[3].0 = -0.5;
    let (sides, _, rails) = dish_operands(&back, 0.0, 4);
    let r = refusal(railed(&sides, &rails, RailFit::Scale).unwrap_err());
    assert!(matches!(r, LoftRefusal::RailCrossing { .. }), "{r:?}");
}

/// A solid lofted on rails through one curve per section faces out however the sections are
/// given (PF7735): the lowest or the highest first, the curves run either way round. All four are
/// one solid, a frustum of squares 10 and 14 across and 6 high, with a rail up one corner, up two or
/// up all four, about the origin and 1000 off it. Its walls are named in the order the
/// sections are drawn: the first is on the first side.
#[test]
fn a_solid_on_rails_faces_out_whichever_way_its_sections_run() {
    let ends = [(0.0, 5.0), (6.0, 7.0)];
    let want = 2.0 * (100.0 + 140.0 + 196.0);
    for c in [0.0, 1000.0] {
        for n in [1, 2, 4] {
            for down in [false, true] {
                for back in [false, true] {
                    let tag = format!("about {c}, {n} rails, down {down}, back {back}");
                    let mut d = ends.to_vec();
                    if down {
                        d.reverse();
                    }
                    let (_, mut curves, rails) = dish_operands(&d, c, n);
                    let mut first = p3(c, c - d[0].1, d[0].0);
                    if back {
                        for ((z, h), s) in d.iter().zip(&mut curves) {
                            s.curve = polyline(
                                &[(-h, -h), (-h, *h), (*h, *h), (*h, -h), (-h, -h)]
                                    .map(|(x, y)| p3(c + x, c + y, *z)),
                            );
                        }
                        first = p3(c - d[0].1, c, d[0].0);
                    }
                    let guides: Vec<NurbsCurve<3>> = rails.iter().map(|r| polyline(r)).collect();
                    let tol = Accuracy::new(Length::from_mm(1e-3)).unwrap();
                    let made = run(|cx| {
                        loft_rails_space(
                            &curves,
                            &guides,
                            RailFit::Scale,
                            tol,
                            SpaceEnds::Capped,
                            cx,
                        )
                    })
                    .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
                    assert_full(&made.body, &tag);
                    assert_nodes(&made, &guides, 1e-3, &tag);
                    assert_eq!(made.body.faces().count(), 6, "{tag}");
                    let v = volume(&made.body);
                    assert!(close(v, want, 1e-9), "{tag}: volume {v} for {want}");
                    let SpaceSkin::Solid { walls, .. } = &made.faces.skin else {
                        panic!("{tag}: no solid");
                    };
                    let on = made.body.face(walls[0]).unwrap().bounding_box().unwrap();
                    assert!(
                        on.min_distance_to_point(first) < 1e-6,
                        "{tag}: the first wall is {on:?}"
                    );
                }
            }
        }
    }
}
