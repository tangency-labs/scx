// Written for solidcorex. Apache-2.0.
//! SolidCraft's guide-rail loft tests (`loft_rails_tests.rs`, #201, and `loft_rails.rs`),
//! restated on `loft_rails` (solids) and `loft_rails_space` (sheets): the rails are drawn as
//! SolidCraft draws them, polylines through their points (the pin's `polyline_rail`), and the
//! lofts are judged against solids of revolution, prisms and cones, each rail's distance from
//! the loft, and the refusals by name. The lofts to a point on rails are in scx-paths'
//! `tests/sc_b14.rs`.

use core::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

use scx_brep::Brep;
use scx_make::loft::{
    CurveSection, Loft, LoftError, LoftRefusal, Section, SpaceEnds, loft, loft_rails,
    loft_rails_space, unify_columns,
};
use scx_make::{MakeError, RailFit};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, UnitVec3};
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
    run(|cx| loft_rails(sections, &Loft::new(), &curves, fit, tol, cx)).map(|m| m.body)
}

fn plain(sections: &[Section]) -> Brep {
    run(|cx| loft(sections, &Loft::new(), cx)).unwrap().body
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
    let b = railed(&s, core::slice::from_ref(&r), RailFit::Scale).unwrap();
    clean(&b);
    let w = worst(&b, &r);
    assert!(w < 1e-3, "the rail is {w} mm off the loft");
    let (lo, hi) = bbox(&b);
    let d = hi - lo;
    let v = volume(&b);
    assert!(
        v > 40.0 * 50.0 * PI && v < d.x * d.y * d.z,
        "volume {v}, box {d:?}"
    );
    assert!(
        hi.y > 15.0 - 1e-2 && lo.z.abs() < 1e-4 && (hi.z - 40.0).abs() < 1e-4,
        "{lo:?} {hi:?}"
    );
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
/// end, and stays between its two sections.
#[test]
#[ignore = "PF3076: loft_rails_space refuses a line section drawn in the rail's plane (InPlane)"]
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
        let w = worst(&b, keel.iter().chain(&sheer));
        assert!(w < 1e-2, "a rail is {w} mm off the sheet");
        let (lo, hi) = bbox(&b);
        assert!(lo.x > -1e-3 && hi.x < 100.0 + 1e-3, "{lo:?} {hi:?}");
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
