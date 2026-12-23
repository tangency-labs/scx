// Written for solidcorex. Apache-2.0.
//! Lofts to a point (`CO32b`): the apex as a collapsed section, for the default loft
//! ([`loft_to_point`]) and the hull ([`loft_hull_to_point`]). A cone or pyramid on a base of
//! area `A` to an apex `h` above its plane has volume `A h / 3` wherever the apex is
//! (Cavalieri); its flat walls are triangles and a right circular cone's side is
//! `pi r sqrt(r^2 + h^2)`. Every body is checked for validity and for faces that cross, but a
//! section of more than one piece: its walls meet tangent at the apex, where the crossing check
//! leaves them undecided after minutes of work, and they are proved apart by construction
//! (`loft_to_point`'s doc, PF1047), so those are checked for validity and volume.

#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::loft::{
    ApexFaces, LoftEnd, LoftError, LoftFaces, LoftRefusal, Section, loft_hull_to_point,
    loft_to_point,
};
use scx_make::{Made, MakeError};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn polygon(p: &[[f64; 2]]) -> Vec<Segment> {
    (0..p.len())
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

fn square(h: f64) -> Vec<Segment> {
    polygon(&[[-h, -h], [h, -h], [h, h], [-h, h]])
}

fn disk(r: f64) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)]
}

/// The half disk of radius `r` on the x axis: the arc over the top and the diameter back.
fn half_disk(r: f64) -> Vec<Segment> {
    let (a, b) = (Point2::new(r, 0.0), Point2::new(-r, 0.0));
    vec![
        Segment::arc(Point2::new(0.0, 0.0), a, b, Sense::Forward),
        Segment::line(b, a),
    ]
}

fn to_point(sections: &[Section], apex: [f64; 3], start: LoftEnd) -> Made<LoftFaces> {
    let m = loft_to_point(
        sections,
        Point3::new(apex[0], apex[1], apex[2]),
        start,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert_sound(&m.body);
    assert!(m.faces.start.is_some());
    assert_eq!(m.faces.end, None);
    m
}

fn refused(sections: &[Section], apex: [f64; 3]) -> LoftError {
    match loft_to_point(
        sections,
        Point3::new(apex[0], apex[1], apex[2]),
        LoftEnd::Free,
        &mut PlainCx::new().cx(&Document::default()),
    ) {
        Err(MakeError::Loft(e)) => e,
        other => panic!("not a loft error: {other:?}"),
    }
}

fn hull(section: Vec<Segment>, apex: [f64; 3]) -> Result<Made<ApexFaces>, MakeError> {
    let m = loft_hull_to_point(
        &Section::new(level(0.0), section),
        Point3::new(apex[0], apex[1], apex[2]),
        &mut PlainCx::new().cx(&Document::default()),
    )?;
    assert_sound(&m.body);
    Ok(m)
}

fn hull_refused(section: Vec<Segment>, apex: [f64; 3]) -> LoftError {
    match loft_hull_to_point(
        &Section::new(level(0.0), section),
        Point3::new(apex[0], apex[1], apex[2]),
        &mut PlainCx::new().cx(&Document::default()),
    ) {
        Err(MakeError::Loft(e)) => e,
        other => panic!("not a loft error: {other:?}"),
    }
}

/// The loft of `sections` to `apex`, valid, with its start cap and no end cap; the crossing
/// check is not asked (the module doc).
fn to_point_valid(sections: &[Section], apex: [f64; 3]) -> Made<LoftFaces> {
    let m = loft_to_point(
        sections,
        Point3::new(apex[0], apex[1], apex[2]),
        LoftEnd::Free,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let bad = violations(&m.body.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
    assert!(m.faces.start.is_some());
    assert_eq!(m.faces.end, None);
    m
}

/// Sections of more than one piece, which the pin lofts to a point (its
/// `a_curved_section_lofts_to_a_point_as_a_cone`, and a square's pyramid; PF1047): a circle in
/// two halves above its centre is the cone, `pi r^2 h / 3`, one wall a half; a half disk in two
/// quarters and its diameter is half that, three walls; a square of side 20 to a point 30 up is
/// 4000, four triangles, wherever the apex lies over the plane. Through a station the square's
/// pyramid stays valid, four walls.
#[test]
fn a_section_of_more_than_one_piece_lofts_to_a_point() {
    let o = Point2::new(0.0, 0.0);
    let (e, n, w) = (
        Point2::new(5.0, 0.0),
        Point2::new(0.0, 5.0),
        Point2::new(-5.0, 0.0),
    );
    let halves = vec![
        Segment::arc(o, e, w, Sense::Forward),
        Segment::arc(o, w, e, Sense::Forward),
    ];
    let quarters = vec![
        Segment::arc(o, e, n, Sense::Forward),
        Segment::arc(o, n, w, Sense::Forward),
        Segment::line(w, e),
    ];
    let cases = [
        (halves, [0.0, 0.0, 10.0], 2, 250.0 * PI / 3.0),
        (quarters, [0.0, 0.0, 10.0], 3, 125.0 * PI / 3.0),
        (square(10.0), [0.0, 0.0, 30.0], 4, 4000.0),
        (square(10.0), [17.0, -4.0, 30.0], 4, 4000.0),
    ];
    for (section, apex, walls, volume) in cases {
        let m = to_point_valid(&[Section::new(level(0.0), section)], apex);
        assert_eq!(m.faces.walls.len(), walls, "to {apex:?}");
        assert_near(measure(&m.body).volume, volume, 1e-9, "volume");
    }
    let stations = [
        Section::new(level(0.0), square(10.0)),
        Section::new(level(10.0), square(5.0)),
    ];
    let m = to_point_valid(&stations, [0.0, 0.0, 20.0]);
    assert_eq!(m.faces.walls.len(), 4);
    assert!(measure(&m.body).volume > 0.0);
}

/// Valid, and no two faces cross.
fn assert_sound(b: &Brep) {
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let f = scx_check::faces_cross(b, &mut cx).unwrap();
    assert!(f.list.is_empty() && f.undecided.is_empty(), "{f:?}");
}

fn measure(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn assert_near(got: f64, want: f64, tol: f64, what: &str) {
    assert!(
        (got - want).abs() <= tol * want.abs().max(1.0),
        "{what}: {got} vs {want} (relative {tol:e})"
    );
}

/// The side area of a right pyramid on a square of half side `a`, `h` high.
fn pyramid_sides(a: f64, h: f64) -> f64 {
    4.0 * a * (a * a + h * h).sqrt()
}

#[test]
fn a_disk_to_a_point_is_the_cone() {
    let m = to_point(
        &[Section::new(level(0.0), disk(10.0))],
        [0.0, 0.0, 30.0],
        LoftEnd::Free,
    );
    assert_eq!(m.faces.walls.len(), 1);
    // The wall goes once round and its box ends at the cut, not a rounding past it: a box past
    // it is one the intersector has no pieces of.
    let wall = m.body.face(m.faces.walls[0]).unwrap();
    let round = wall.surface().domain().u;
    assert_eq!(round.period(), Some(1.0));
    let uv = wall.uv_box().unwrap();
    assert_eq!((uv.min().x, uv.max().x), (0.0, 1.0));
    let got = measure(&m.body);
    assert_near(got.volume, PI * 100.0 * 30.0 / 3.0, 1e-9, "volume");
    let side = PI * 10.0 * (100.0f64 + 900.0).sqrt();
    assert_near(got.area, PI * 100.0 + side, 1e-9, "area");
}

#[test]
fn an_apex_off_the_axis_keeps_the_volume() {
    // Cavalieri: A h / 3 wherever the apex is; the apex below the plane lofts downward.
    for apex in [[7.0, -3.0, 12.0], [-25.0, 4.0, -12.0]] {
        let m = to_point(&[Section::new(level(0.0), disk(10.0))], apex, LoftEnd::Free);
        assert_near(
            measure(&m.body).volume,
            PI * 100.0 * 12.0 / 3.0,
            1e-9,
            "cone",
        );
    }
}

#[test]
fn circles_on_the_way_to_the_apex_keep_the_cone() {
    // Similar sections shrinking linearly toward the apex: the skin's data is linear in its
    // parameter (heights 0, 10, 20 over 20), so the interpolant is the straight cone.
    let m = to_point(
        &[
            Section::new(level(0.0), disk(10.0)),
            Section::new(level(10.0), disk(5.0)),
        ],
        [0.0, 0.0, 20.0],
        LoftEnd::Free,
    );
    let got = measure(&m.body);
    assert_near(got.volume, PI * 100.0 * 20.0 / 3.0, 1e-9, "volume");
    let side = PI * 10.0 * (100.0f64 + 400.0).sqrt();
    assert_near(got.area, PI * 100.0 + side, 1e-9, "area");
}

#[test]
fn the_hull_and_the_default_agree_on_a_cone() {
    let apex = [3.0, 1.0, 18.0];
    let h = hull(disk(10.0), apex).unwrap();
    let d = to_point(&[Section::new(level(0.0), disk(10.0))], apex, LoftEnd::Free);
    let (a, b) = (measure(&h.body), measure(&d.body));
    assert_near(a.volume, b.volume, 1e-9, "volume");
    assert_near(a.area, b.area, 1e-9, "area");
}

#[test]
fn a_loft_to_a_point_is_refused_by_name() {
    let base = || Section::new(level(0.0), square(10.0));
    let e = refused(&[base()], [5.0, 5.0, 0.0]);
    assert_eq!(e, LoftError::Refused(LoftRefusal::StepInPlane));
    assert_eq!(e.name(), "loft_step_in_plane");
    let two = [base(), Section::new(level(10.0), square(5.0))];
    for z in [10.0, 4.0] {
        let e = refused(&two, [0.0, 0.0, z]);
        assert_eq!(e, LoftError::Refused(LoftRefusal::ApexNotAhead));
        assert_eq!(e.name(), "loft_apex_not_ahead");
    }
    let e = refused(&[base()], [f64::NAN, 0.0, 1.0]);
    assert_eq!(e, LoftError::Refused(LoftRefusal::NotFinite { section: 1 }));
    let e = refused(&[], [0.0, 0.0, 1.0]);
    assert_eq!(
        e,
        LoftError::Refused(LoftRefusal::TooFewSections { count: 0 })
    );
}

#[test]
fn the_hull_of_a_square_and_a_point_is_four_flat_triangles() {
    let m = hull(square(10.0), [0.0, 0.0, 30.0]).unwrap();
    assert_eq!(m.faces.walls.len(), 4);
    for &f in &m.faces.walls {
        assert!(matches!(
            m.body.face(f).unwrap().surface(),
            Surface::Plane(_)
        ));
    }
    let got = measure(&m.body);
    assert_near(got.volume, 4000.0, 1e-9, "volume");
    assert_near(got.area, 400.0 + pyramid_sides(10.0, 30.0), 1e-9, "area");
}

#[test]
fn the_hull_of_a_disk_and_a_point_is_the_oblique_cone() {
    let m = hull(disk(10.0), [6.0, -4.0, 15.0]).unwrap();
    assert_eq!(m.faces.walls.len(), 1);
    assert_near(
        measure(&m.body).volume,
        PI * 100.0 * 15.0 / 3.0,
        1e-9,
        "volume",
    );
    let m = hull(disk(10.0), [0.0, 0.0, -30.0]).unwrap();
    let got = measure(&m.body);
    assert_near(got.volume, PI * 100.0 * 10.0, 1e-9, "volume below");
    let side = PI * 10.0 * (100.0f64 + 900.0).sqrt();
    assert_near(got.area, PI * 100.0 + side, 1e-9, "area below");
}

#[test]
fn a_cone_beside_flat_walls_is_built() {
    // A rounded square's pyramid: four triangles and four oblique cones.
    let (a, c) = (10.0, 5.0);
    let q = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(q(-c, -a), q(c, -a)),
        Segment::arc(q(c, -c), q(c, -a), q(a, -c), Sense::Forward),
        Segment::line(q(a, -c), q(a, c)),
        Segment::arc(q(c, c), q(a, c), q(c, a), Sense::Forward),
        Segment::line(q(c, a), q(-c, a)),
        Segment::arc(q(-c, c), q(-c, a), q(-a, c), Sense::Forward),
        Segment::line(q(-a, c), q(-a, -c)),
        Segment::arc(q(-c, -c), q(-a, -c), q(-c, -a), Sense::Forward),
    ];
    // Built; the crossing check leaves the walls' pairs at the apex undecided (`Owed::ApexCrossing`
    // in scx-paths), so this does not go through `assert_sound`.
    let m = loft_hull_to_point(
        &Section::new(level(0.0), segs),
        Point3::new(0.0, 0.0, 30.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert_eq!(m.faces.walls.len(), 8);
    let area = 400.0 - (4.0 - PI) * c * c;
    assert_near(measure(&m.body).volume, area * 30.0 / 3.0, 1e-9, "volume");
}

#[test]
fn a_flat_wall_that_cuts_the_cone_at_its_apex_is_built() {
    // A half disc: the diameter's triangle and the arc's cone share the apex and the crossing
    // check leaves them undecided (`Owed::ApexCrossing` in scx-paths); the body is built and
    // is the area times a third of the height.
    let m = loft_hull_to_point(
        &Section::new(level(0.0), half_disk(10.0)),
        Point3::new(2.0, 3.0, 12.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert_eq!(m.faces.walls.len(), 2);
    assert_near(
        measure(&m.body).volume,
        PI * 100.0 / 2.0 * 12.0 / 3.0,
        1e-9,
        "volume",
    );
}

#[test]
fn a_hull_to_a_point_is_refused_by_name() {
    let l = polygon(&[
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 10.0],
        [10.0, 10.0],
        [10.0, 20.0],
        [0.0, 20.0],
    ]);
    let e = hull_refused(l, [5.0, 5.0, 10.0]);
    assert_eq!(e, LoftError::Refused(LoftRefusal::NotConvex { section: 0 }));
    let e = hull_refused(square(10.0), [30.0, 0.0, 0.0]);
    assert_eq!(e, LoftError::Refused(LoftRefusal::StepInPlane));
    let e = hull_refused(square(10.0), [0.0, f64::INFINITY, 3.0]);
    assert_eq!(e, LoftError::Refused(LoftRefusal::NotFinite { section: 1 }));
}

/// Pin #23608 (`apex_above`): the application learns which side of a section's plane an apex
/// lies on, proved, to wind the section toward it. Here the loft winds itself: an apex on
/// either side of the one section's plane, and of the same plane turned over, gives the same
/// cone, `π r² h / 3`; an apex in the plane or within its resolution is refused by name.
#[test]
fn an_apex_on_either_side_of_the_section_gives_the_same_cone() {
    let over = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let want = PI * 100.0 * 20.0 / 3.0;
    for frame in [level(0.0), over] {
        for z in [20.0, -20.0] {
            let m = to_point(
                &[Section::new(frame, disk(10.0))],
                [0.0, 0.0, z],
                LoftEnd::Free,
            );
            let v = measure(&m.body).volume;
            assert_near(v, want, 1e-9, "volume");
        }
        let res = Document::default().resolution().zone().mm();
        for z in [0.0, res / 2.0, -res / 2.0] {
            let e = refused(&[Section::new(frame, disk(10.0))], [0.0, 0.0, z]);
            assert_eq!(e, LoftError::Refused(LoftRefusal::StepInPlane), "{z}");
        }
    }
}

/// The arch of the pin's joined spans: a cubic from `(20, 0)` over to `(-20, 0)`
/// and the line back, at `k` of its size; the cubic whole, or cut at a quarter into two pieces
/// told to be one drawn curve.
fn arch(z: f64, k: f64, split: bool) -> Section {
    let p = [[20.0, 0.0], [20.0, 30.0], [-20.0, 30.0], [-20.0, 0.0]].map(|q| [q[0] * k, q[1] * k]);
    let mid = |a: [f64; 2], b: [f64; 2]| [0, 1].map(|i| a[i] + (b[i] - a[i]) * 0.25);
    let cubic = |p: [[f64; 2]; 4]| {
        let [a, b, c, d] = p.map(|q| Point2::new(q[0], q[1]));
        Segment::cubic(a, b, c, d)
    };
    let base = Segment::line(Point2::new(p[3][0], p[3][1]), Point2::new(p[0][0], p[0][1]));
    if !split {
        return Section::new(level(z), vec![cubic(p), base]).with_joins(vec![false, false]);
    }
    let (a, b, c) = (mid(p[0], p[1]), mid(p[1], p[2]), mid(p[2], p[3]));
    let (d, e) = (mid(a, b), mid(b, c));
    let f = mid(d, e);
    Section::new(
        level(z),
        vec![cubic([p[0], a, d, f]), cubic([f, e, c, p[3]]), base],
    )
    .with_joins(vec![false, true, false])
}

/// The pin's `a_loft_of_three_or_more_sections_closes_at_a_point` (#34991): sections on one cone
/// or pyramid with the point as its apex loft into that solid, `A h / 3`, whichever way their
/// planes face; a circle, a rounded slot and a point into one valid solid of less volume than their cylinder.
#[test]
fn sections_on_one_cone_loft_to_its_apex() {
    let down = |z: f64| {
        Frame::new(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, -1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let cone = |f: &dyn Fn(f64) -> Frame| {
        [
            Section::new(f(0.0), disk(15.0)),
            Section::new(f(10.0), disk(10.0)),
        ]
    };
    let pyramid = |f: &dyn Fn(f64) -> Frame| {
        [
            Section::new(f(0.0), square(10.0)),
            Section::new(f(10.0), square(5.0)),
        ]
    };
    for f in [&level as &dyn Fn(f64) -> Frame, &down] {
        let m = to_point(&cone(f), [0.0, 0.0, 30.0], LoftEnd::Free);
        assert_near(measure(&m.body).volume, PI * 2250.0, 1e-9, "cone");
        let m = to_point_valid(&pyramid(f), [0.0, 0.0, 20.0]);
        assert_eq!(m.faces.walls.len(), 4);
        assert_near(measure(&m.body).volume, 8000.0 / 3.0, 1e-9, "pyramid");
    }
    let (x, y, r) = (12.0, 5.0, 3.0);
    let corner = |cx: f64, cy: f64, a: [f64; 2], b: [f64; 2]| {
        Segment::arc(
            Point2::new(cx, cy),
            Point2::new(cx + a[0], cy + a[1]),
            Point2::new(cx + b[0], cy + b[1]),
            Sense::Forward,
        )
    };
    let side =
        |a: [f64; 2], b: [f64; 2]| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]));
    let slot = vec![
        side([r - x, -y], [x - r, -y]),
        corner(x - r, r - y, [0.0, -r], [r, 0.0]),
        side([x, r - y], [x, y - r]),
        corner(x - r, y - r, [r, 0.0], [0.0, r]),
        side([x - r, y], [r - x, y]),
        corner(r - x, y - r, [0.0, r], [-r, 0.0]),
        side([-x, y - r], [-x, r - y]),
        corner(r - x, r - y, [-r, 0.0], [0.0, -r]),
    ];
    let hull = to_point_valid(
        &[
            Section::new(level(0.0), disk(15.0)),
            Section::new(level(15.0), slot),
        ],
        [0.0, 0.0, 30.0],
    );
    let v = measure(&hull.body).volume;
    assert!(v > 0.0 && v < PI * 225.0 * 30.0, "{v}");
}

/// The pin's `a_loft_to_a_point_not_past_its_last_section_is_refused` and
/// `a_loft_to_a_point_saved_by_0_69_0_builds_on_open` (#34991): circles of radius 15 at 0 and
/// 10 at 20 to a point between them, on the last one's plane or behind the first are refused; to
/// the point at 30 they are one solid of a wall and a base whose volume lies between the frustum
/// with the cone on it (the wall bows out past those) and the cylinder round them.
#[test]
fn a_point_past_the_last_circle_builds_and_one_before_it_is_refused() {
    let two = [
        Section::new(level(0.0), disk(15.0)),
        Section::new(level(20.0), disk(10.0)),
    ];
    for z in [10.0, 20.0, -10.0] {
        let e = refused(&two, [0.0, 0.0, z]);
        assert_eq!(e, LoftError::Refused(LoftRefusal::ApexNotAhead), "{z}");
    }
    let m = to_point(&two, [0.0, 0.0, 30.0], LoftEnd::Free);
    assert_eq!(m.faces.walls.len(), 1);
    let v = measure(&m.body).volume;
    let low = PI * 20.0 / 3.0 * (225.0 + 100.0 + 150.0) + PI * 100.0 * 10.0 / 3.0;
    assert!(v > low && v < PI * 225.0 * 30.0, "{v} against {low}");
    let wall = m.body.face(m.faces.walls[0]).unwrap().surface();
    for i in 0..8 {
        let (x, y) = (
            10.0 * fmath::cos(f64::from(i)),
            10.0 * fmath::sin(f64::from(i)),
        );
        let off = wall
            .invert(
                Point3::new(x, y, 20.0),
                None,
                None,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .foot()
            .distance;
        assert!(off < 1e-9, "the second circle is on the wall: {off}");
    }
}

/// The pin's `a_loft_to_a_point_places_its_rows_by_the_drawn_curves` (#34991): how a drawn curve
/// is cut into pieces moves no row, so three arches to a point are one body, each arch whole or
/// cut in two.
#[test]
fn a_cut_in_a_drawn_curve_does_not_move_the_loft_to_a_point() {
    let loft = |split: bool| {
        let s = [(0.0, 1.0), (30.0, 0.8), (60.0, 0.6)].map(|(z, k)| arch(z, k, split));
        to_point_valid(&s, [0.0, 5.0, 100.0])
    };
    let (whole, cut) = (loft(false), loft(true));
    assert_eq!(whole.faces.walls.len(), cut.faces.walls.len());
    let (a, b) = (measure(&whole.body), measure(&cut.body));
    assert_near(b.volume, a.volume, 1e-9, "volume");
    assert_near(b.area, a.area, 1e-9, "area");
    assert!(a.centroid().unwrap().distance(b.centroid().unwrap()) < 1e-7);
}

/// Sections up a dome loft into about that dome, circles whole or in halves. The dome of radius 30
/// whose level cuts are squares of half side `sqrt(900 - z^2)` holds `4 (2/3) 30^3 = 72000`; the
/// loft through its cuts at 0, 15 and 26 is within half a percent of it. One through circles of
/// a ball is the same drawn whole or in two halves. The pin spaces the sections by their centres'
/// distances: 64490 for the squares, and 55149 or 81289 for the circles, whole or in halves.
#[test]
fn sections_up_a_dome_loft_into_it_however_they_are_drawn() {
    let r = |z: f64| (900.0 - z * z).sqrt();
    let squares = [0.0, 15.0, 26.0].map(|z| Section::new(level(z), square(r(z))));
    let v = measure(&to_point_valid(&squares, [0.0, 0.0, 30.0]).body).volume;
    assert_near(v, 72000.0, 5e-3, "the dome of squares");

    let halves = |r: f64| {
        let (a, b) = (Point2::new(r, 0.0), Point2::new(-r, 0.0));
        let o = Point2::new(0.0, 0.0);
        vec![
            Segment::arc(o, a, b, Sense::Forward),
            Segment::arc(o, b, a, Sense::Forward),
        ]
    };
    let whole = [0.0, 24.0].map(|z| Section::new(level(z), disk(r(z))));
    let cut = [0.0, 24.0].map(|z| Section::new(level(z), halves(r(z))));
    let [a, b] = [whole, cut].map(|s| measure(&to_point_valid(&s, [0.0, 0.0, 30.0]).body).volume);
    assert_near(b, a, 1e-9, "circles whole and in halves");
    assert!(
        a < PI * 900.0 * 30.0,
        "no more than the cylinder round them holds: {a}"
    );
}
