// Written for solidcorex. Apache-2.0.
//! Domes on planar faces against their closed forms (research 78 LO9; the pin's
//! `O/dome_tests.rs`, 14 tests): a face raised into a smooth cap of height `h` whose outline
//! is the face's own edges and whose apex is `h` above the face's centroid along the outward
//! normal. The elliptical dome has volume `(2/3) A h` over area `A`, for every star-shaped
//! outline (each section at height `h sin t` is the outline scaled by `cos t` about the
//! centroid); a circle's elliptical dome is the half ellipsoid, a circle's spherical dome the
//! spherical cap. Judged against these closed forms, never against the pin's output.
//!
//! Beyond the pin's list: the body passes `scx_check` as a solid, the new body is made in one
//! Draft so its face and edge counts are exact, the unproven star verdict is its own error,
//! and a reversed (flipped-sense) face domes the same way.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_PI_2, PI};
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeGeom, EdgeShape, FaceId, ShellRecord, VertexRecord};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Line};
use scx_local::{DomeRefusal, DomeShape, LocalError, LocalRefusal, Profile, dome};
use scx_make::{Bound, Span, block, cylinder, extrude, face};
use scx_mass::{MassSpec, RelAccuracy, face_area, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn doc() -> Document {
    Document::default()
}

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn run(body: &Brep, face: FaceId, h: f64, shape: DomeShape) -> Result<Brep, LocalError> {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    dome(body, face, mm(h), shape, &mut cx).map(|d| d.body)
}

fn outward() -> DomeShape {
    DomeShape::Outward(Profile::Elliptical)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The highest point of the body: the apex vertex, with every sampled point of every NURBS face
/// checked not to rise above it (the body's own box is the control hull's, not tight).
fn top_z(b: &Brep) -> f64 {
    let apex = b.vertices().map(|v| v.point().z).fold(f64::MIN, f64::max);
    for f in b.faces() {
        if let Surface::Nurbs(n) = f.surface() {
            let d = n.domain();
            for i in 0..=24 {
                for j in 0..=24 {
                    let u = d.x_interval().min() + d.x_interval().length() * f64::from(i) / 24.0;
                    let v = d.y_interval().min() + d.y_interval().length() * f64::from(j) / 24.0;
                    let z = f.surface().point(Point2::new(u, v)).z;
                    assert!(z <= apex + 1e-9, "a cap point {z} above the apex {apex}");
                }
            }
        }
    }
    apex
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

#[track_caller]
fn is_solid(body: &Brep) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let class = scx_check::check(body, &mut cx, Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn region(outer: Vec<Segment>) -> Region {
    Region::new(outer, vec![], doc().resolution()).unwrap()
}

fn polygon(points: &[[f64; 2]]) -> Vec<Segment> {
    (0..points.len())
        .map(|i| {
            let (a, b) = (points[i], points[(i + 1) % points.len()]);
            Segment::line(p(a[0], a[1]), p(b[0], b[1]))
        })
        .collect()
}

fn quarter(centre: [f64; 2], r: f64, from: f64) -> Segment {
    let at = |a: f64| p(centre[0] + r * a.cos(), centre[1] + r * a.sin());
    Segment::arc(
        p(centre[0], centre[1]),
        at(from),
        at(from + FRAC_PI_2),
        Sense::Forward,
    )
}

/// The prism of `outer` from `z = 0` to `height`, and its top face.
fn prism(outer: Vec<Segment>, height: f64) -> (Brep, FaceId) {
    let made = extrude(
        &region(outer),
        &plain(),
        Span::new(mm(0.0), mm(height)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    (made.body, made.faces.end)
}

fn slot() -> Vec<Segment> {
    let r = 5.0;
    vec![
        Segment::line(p(-10.0, -r), p(10.0, -r)),
        quarter([10.0, 0.0], r, -FRAC_PI_2),
        quarter([10.0, 0.0], r, 0.0),
        Segment::line(p(10.0, r), p(-10.0, r)),
        quarter([-10.0, 0.0], r, FRAC_PI_2),
        quarter([-10.0, 0.0], r, PI),
    ]
}

fn pentagon(radius: f64) -> Vec<Segment> {
    let corners: Vec<[f64; 2]> = (0..5)
        .map(|k| {
            let a = FRAC_PI_2 + 2.0 * PI * f64::from(k) / 5.0;
            [radius * a.cos(), radius * a.sin()]
        })
        .collect();
    polygon(&corners)
}

/// The U-shaped outline of area 52, whose area centroid lies in the notch between the arms,
/// outside the material.
fn u_shape() -> Vec<Segment> {
    polygon(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [8.0, 10.0],
        [8.0, 2.0],
        [2.0, 2.0],
        [2.0, 10.0],
        [0.0, 10.0],
    ])
}

fn the_block() -> (Brep, FaceId) {
    let made = block(
        &plain(),
        [mm(30.0), mm(20.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    (made.body, made.faces.top)
}

fn the_cylinder() -> (Brep, FaceId, FaceId) {
    let made = cylinder(&plain(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
    (made.body, made.faces.top, made.faces.wall)
}

#[track_caller]
fn volume_is(body: &Brep, exact: f64) {
    let v = volume(body);
    assert!(
        (v - exact).abs() <= exact * 1e-9,
        "volume {v:.12} vs {exact}"
    );
}

#[test]
fn a_box_top_domed_ten_millimetres_is_exact_and_valid() {
    let (b, top) = the_block();
    let domed = run(&b, top, 10.0, outward()).unwrap();
    // the block 6000 plus (2/3) * (30 * 20) * 10
    volume_is(&domed, 6000.0 + 4000.0);
    // the apex is exactly 10 above the top
    assert!(
        (top_z(&domed) - 20.0).abs() <= 1e-9,
        "top {}",
        top_z(&domed)
    );
    is_solid(&domed);
}

#[test]
fn a_pentagon_top_domed_matches_two_thirds_a_h() {
    let (b, top) = prism(pentagon(10.0), 10.0);
    let domed = run(&b, top, 10.0, outward()).unwrap();
    // a regular pentagon of circumradius R has area (5/2) R^2 sin 72 degrees
    let area = 2.5 * 100.0 * (2.0 * PI / 5.0).sin();
    volume_is(&domed, area * 10.0 + (2.0 / 3.0) * area * 10.0);
    assert!((top_z(&domed) - 20.0).abs() <= 1e-9);
    is_solid(&domed);
}

#[test]
fn a_slot_top_domed_matches_two_thirds_a_h() {
    let (b, top) = prism(slot(), 10.0);
    let domed = run(&b, top, 4.0, outward()).unwrap();
    let area = 200.0 + 25.0 * PI;
    volume_is(&domed, area * 10.0 + (2.0 / 3.0) * area * 4.0);
    assert!((top_z(&domed) - 14.0).abs() <= 1e-9);
    is_solid(&domed);
}

/// SolidCraft's rounded lens (#35633, solidcore #35646): two arcs over the chord `2 c` of rise
/// `s`, their corners rounded with `f`, all tangent. The smooth outline is joined of arcs whose
/// conics end at unequal weights, and the joined curve must still be each arc.
#[test]
fn a_rounded_lens_top_domed_matches_two_thirds_a_h() {
    let (c, s) = (4.849_323_959_357_473_5_f64, 1.835_618_392_133_565_8_f64);
    let (f, height, h) = (0.64_f64, 2.0, 4.139);
    let r = (c * c + s * s) / (2.0 * s);
    let d = r - s;
    // The rounds' centres stand `x` either side; each big arc runs `reach` either way of the middle.
    let x = ((r - f) * (r - f) - d * d).sqrt();
    let reach = (x / (r - f)).asin();
    let arc = |centre: [f64; 2], radius: f64, from: f64, to: f64| {
        let at = |a: f64| p(centre[0] + radius * a.cos(), centre[1] + radius * a.sin());
        Segment::arc(p(centre[0], centre[1]), at(from), at(to), Sense::Forward)
    };
    let lens = vec![
        arc([0.0, -d], r, FRAC_PI_2 - reach, FRAC_PI_2 + reach),
        arc([-x, 0.0], f, FRAC_PI_2 + reach, 3.0 * FRAC_PI_2 - reach),
        arc(
            [0.0, d],
            r,
            3.0 * FRAC_PI_2 - reach,
            3.0 * FRAC_PI_2 + reach,
        ),
        arc([x, 0.0], f, reach - FRAC_PI_2, FRAC_PI_2 - reach),
    ];
    let (b, top) = prism(lens, height);
    // Each half: the big arc's sector less the triangle under it, and the rounds' two sectors.
    let area = 2.0 * (r * r * reach - x * d + f * f * (FRAC_PI_2 - reach));
    volume_is(&b, area * height);
    let domed = run(&b, top, h, outward()).unwrap();
    volume_is(&domed, area * (height + 2.0 / 3.0 * h));
    assert!((top_z(&domed) - height - h).abs() <= 1e-9);
    is_solid(&domed);
}

#[test]
fn a_circular_top_elliptical_is_the_half_ellipsoid() {
    let (b, top, _) = the_cylinder();
    let domed = run(&b, top, 6.0, outward()).unwrap();
    // the cylinder 25 pi 10 plus the half ellipsoid (2/3) pi r^2 h
    volume_is(&domed, 250.0 * PI + (2.0 / 3.0) * PI * 25.0 * 6.0);
    assert!((top_z(&domed) - 16.0).abs() <= 1e-9);
    is_solid(&domed);
}

#[test]
fn a_circular_top_spherical_is_the_spherical_cap() {
    let (b, top, _) = the_cylinder();
    let domed = run(&b, top, 3.0, DomeShape::Outward(Profile::Spherical)).unwrap();
    // the sphere radius R = (r^2 + h^2) / (2h); its cap has volume pi h^2 (3R - h) / 3
    let h = 3.0_f64;
    let big_r = (25.0 + h * h) / (2.0 * h);
    let cap = PI * h * h * (3.0 * big_r - h) / 3.0;
    volume_is(&domed, 250.0 * PI + cap);
    assert!((top_z(&domed) - 13.0).abs() <= 1e-9);
    is_solid(&domed);
}

/// #744: the circle's off-curve control points used to make the meridian turn
/// through 170 degrees just above h = 40.7 on R5. The surface never folds.
#[test]
fn a_spherical_dome_checks_clean_up_to_nearly_a_whole_ball() {
    let check = |r: f64, length: f64, h: f64| {
        let rod = cylinder(&plain(), mm(r), mm(length), &mut PlainCx::new().cx(&doc())).unwrap();
        let body = run(
            &rod.body,
            rod.faces.top,
            h,
            DomeShape::Outward(Profile::Spherical),
        )
        .unwrap();
        let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
        assert!(
            found.is_proved() && found.class == Class::Solid,
            "r {r}, h {h}: {found:?}"
        );

        // Integrate the circular sections of the rod and cap separately.
        volume_is(
            &body,
            PI * (r * r * length + h * (3.0 * r * r + h * h) / 6.0),
        );
        let radius = (r * r + h * h) / (2.0 * h);
        let centre = Point3::new(0.0, 0.0, length + h - radius);
        let cap = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .unwrap();
        let Surface::Nurbs(net) = cap.surface() else {
            unreachable!()
        };
        assert!(!scx_surface::net_turns_back(net));
        // Check the sphere across both spans, including their join and the pole.
        let u = net.domain().x_interval();
        for i in 0..=8 {
            for j in 0..=8 {
                let uv = p(
                    u.min() + u.length() * f64::from(i) / 8.0,
                    f64::from(j) / 8.0,
                );
                let point = cap.surface().point(uv);
                assert!(
                    (point.distance(centre) - radius).abs() <= 1e-12 * radius,
                    "r {r}, h {h}, {uv:?}: {point:?}"
                );
            }
        }
    };
    // Both sides of the hemisphere and of the old control-net threshold.
    for h in [4.99, 5.0, 5.01, 20.0, 40.0, 40.6, 40.8, 45.0, 50.0, 100.0] {
        check(5.0, 10.0, h);
    }
    for scale in [0.1, 10.0] {
        check(5.0 * scale, 10.0 * scale, 45.0 * scale);
    }
}

/// The apex of the cap's net is one point to the bit, at heights where a point multiplied by its
/// weight and divided again is not: an offset refuses a side that is one point to rounding only.
#[test]
fn the_apex_of_a_spherical_dome_is_one_point_to_the_bit() {
    let (b, top, _) = the_cylinder();
    for h in [5.5, 13.5, 15.5, 18.5, 41.0] {
        let body = run(&b, top, h, DomeShape::Outward(Profile::Spherical)).unwrap();
        let cap = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .unwrap();
        let Surface::Nurbs(net) = cap.surface() else {
            unreachable!()
        };
        let points = net.points();
        let apex = |i: usize| points.row(i).unwrap().last().unwrap().map(f64::to_bits);
        assert!((1..points.nrows()).all(|i| apex(i) == apex(0)), "h {h}");
    }
}

/// A large spherical dome turned, mirrored and scaled is clean by the Full check: the net's own
/// apex is one point to its products' rounding, where the check's forms of so large a cap round by
/// more than it takes for a point (row PF10695).
#[test]
fn a_large_spherical_dome_is_clean_wherever_it_stands() {
    let turned =
        Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let mirrored = Affine::reflection(Point3::ORIGIN, Vec3::new(1.0, 1.0, 0.3)).unwrap();
    let scaled = Affine::uniform_scaling(Point3::ORIGIN, 3.7).unwrap();
    for (r, h) in [(50.0, 1000.0), (500.0, 550.0), (1000.0, 1100.0)] {
        let rod = cylinder(&plain(), mm(r), mm(2.0 * r), &mut PlainCx::new().cx(&doc())).unwrap();
        let shape = DomeShape::Outward(Profile::Spherical);
        let body = run(&rod.body, rod.faces.top, h, shape).unwrap();
        for (name, by) in [
            ("turned", &turned),
            ("mirrored", &mirrored),
            ("scaled", &scaled),
        ] {
            let mut moved = body.clone().into_draft();
            moved.transform(by, &doc()).unwrap();
            let moved = moved.finish(&doc()).unwrap().0;
            let found =
                scx_check::check(&moved, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
            assert!(
                found.is_clean(),
                "radius {r}, {name}: {:?}",
                found.undecided
            );
        }
    }
}

/// Keep the same weights, seam and collapsed pole, but make the surface really
/// retrace itself. The two inner controls straddle the rim with equal weights,
/// so at the middle knot the surface returns to the rim after moving past it.
#[test]
fn a_dome_that_retraces_its_meridians_is_still_flagged() {
    let (b, top, _) = the_cylinder();
    let body = run(&b, top, 45.0, DomeShape::Outward(Profile::Spherical)).unwrap();
    let cap = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .unwrap();
    let Surface::Nurbs(net) = cap.surface() else {
        unreachable!()
    };
    let mut points = net.points().clone();
    for i in 0..points.nrows() {
        let [rim, first, second, apex] = points.row_mut(i).unwrap() else {
            panic!("expected two spans")
        };
        let a = Point3::from_array(*rim);
        let step = (Point3::from_array(*apex) - a) * 0.5;
        *first = (a - step).to_array();
        *second = (a + step).to_array();
    }
    let folded = net.with_points(points).unwrap();
    let at = |v| {
        Point3::from_array(
            folded
                .point([0.0, v], [scx_nurbs::Approach::Above; 2])
                .unwrap(),
        )
    };
    assert!(at(0.25).distance(at(0.0)) > 1.0);
    assert!(at(0.5).distance(at(0.0)) < 1e-12);
    let health = scx_surface::nurbs_health(&folded);
    assert!(
        health.flaws.contains(&scx_surface::Flaw::Folds),
        "{health:?}"
    );
}

#[test]
fn a_dome_on_a_circle_keeps_the_face_count_and_adds_one_seam_edge() {
    let (b, top, _) = the_cylinder();
    let before = counts(&b);
    let domed = run(&b, top, 6.0, outward()).unwrap();
    let after = counts(&domed);
    // an outline without corners is one smooth run: one cap face for the top face, its seam
    // the one edge added, the apex the one vertex; scx also counts the pole, a collapsed edge
    // at the apex (the pin has none), so the edges grow by two
    assert_eq!(after[0], before[0], "faces {after:?}");
    assert_eq!(after[1], before[1] + 2, "edges {after:?}");
    assert_eq!(after[2], before[2] + 1, "vertices {after:?}");
}

#[test]
fn a_dome_on_a_box_top_has_a_face_per_side_and_an_edge_per_corner() {
    let (b, top) = the_block();
    let before = counts(&b);
    let domed = run(&b, top, 10.0, outward()).unwrap();
    let after = counts(&domed);
    // a face's surface must be smooth across its knots, so the cap is one face per smooth run
    // of the outline: four for the top face, a meridian edge from each corner to the apex, and
    // each face's pole, a collapsed edge at the apex (scx has them, the pin does not)
    assert_eq!(after[0], before[0] + 3, "faces {after:?}");
    assert_eq!(after[1], before[1] + 8, "edges {after:?}");
    assert_eq!(after[2], before[2] + 1, "vertices {after:?}");
}

#[test]
fn a_bottom_face_domes_downward_along_its_outward_normal() {
    let made = block(
        &plain(),
        [mm(30.0), mm(20.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let domed = run(&made.body, made.faces.bottom, 10.0, outward()).unwrap();
    volume_is(&domed, 6000.0 + 4000.0);
    let low = domed
        .vertices()
        .map(|v| v.point().z)
        .fold(f64::MAX, f64::min);
    assert!((low + 10.0).abs() <= 1e-9, "apex {low}");
    is_solid(&domed);
}

#[test]
fn a_dome_on_a_non_planar_face_is_refused() {
    let (b, _, wall) = the_cylinder();
    let err = run(&b, wall, 2.0, outward()).err();
    assert_eq!(
        err,
        Some(LocalError::Refused(LocalRefusal::Dome(
            DomeRefusal::NotPlanar
        )))
    );
}

#[test]
fn a_dome_on_a_face_with_a_hole_is_refused() {
    let outer = polygon(&[[0.0, 0.0], [30.0, 0.0], [30.0, 20.0], [0.0, 20.0]]);
    let hole = vec![Segment::circle(p(15.0, 10.0), 3.0, Sense::Reversed)];
    let r = Region::new(outer, vec![hole], doc().resolution()).unwrap();
    let made = extrude(
        &r,
        &plain(),
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let err = run(&made.body, made.faces.end, 4.0, outward()).err();
    assert_eq!(
        err,
        Some(LocalError::Refused(LocalRefusal::Dome(DomeRefusal::Holes)))
    );
}

#[test]
fn a_teardrop_top_domed_matches_two_thirds_a_h() {
    // a circle of radius 5 about the origin and the two tangents to it from (0, -10): the
    // tangent points are at -30 and 210 degrees, the tangents sqrt(75) long
    let r = 5.0_f64;
    let (from, to) = (-PI / 6.0, 7.0 * PI / 6.0);
    let start = p(r * from.cos(), r * from.sin());
    let end = p(r * to.cos(), r * to.sin());
    let profile = vec![
        Segment::line(p(0.0, -10.0), start),
        Segment::arc(p(0.0, 0.0), start, end, Sense::Forward),
        Segment::line(end, p(0.0, -10.0)),
    ];
    let (b, top) = prism(profile, 10.0);
    let domed = run(&b, top, 4.0, outward()).unwrap();
    // the kite of the two tangents and two radii, r sqrt(75), plus the 240 degree sector
    let area = r * 75.0_f64.sqrt() + (2.0 / 3.0) * PI * r * r;
    volume_is(&domed, area * 10.0 + (2.0 / 3.0) * area * 4.0);
    assert!((top_z(&domed) - 14.0).abs() <= 1e-9);
    is_solid(&domed);
}

#[test]
fn a_dome_on_an_outline_the_centroid_does_not_see_round_is_refused() {
    let (b, top) = prism(u_shape(), 10.0);
    let err = run(&b, top, 4.0, outward()).err();
    assert_eq!(
        err,
        Some(LocalError::Refused(LocalRefusal::Dome(
            DomeRefusal::NotStar
        )))
    );
}

#[test]
fn a_dome_height_that_is_not_positive_or_finite_is_refused() {
    let (b, top) = the_block();
    for h in [0.0, -1.0] {
        let err = run(&b, top, h, outward()).err();
        assert_eq!(
            err,
            Some(LocalError::Refused(LocalRefusal::Dome(
                DomeRefusal::NonPositiveHeight
            ))),
            "h {h}"
        );
    }
    for h in [f64::NAN, f64::INFINITY] {
        let err = run(&b, top, h, outward()).err();
        assert_eq!(
            err,
            Some(LocalError::Refused(LocalRefusal::Dome(
                DomeRefusal::NonFiniteHeight
            ))),
            "h {h}"
        );
    }
}

#[test]
fn a_spherical_dome_needs_a_circular_face() {
    let (b, top) = the_block();
    let err = run(&b, top, 4.0, DomeShape::Outward(Profile::Spherical)).err();
    assert_eq!(
        err,
        Some(LocalError::Refused(LocalRefusal::Dome(
            DomeRefusal::SphericalNeedsCircle
        )))
    );
}

/// `body` hollowed from `face`: `want` its volume by the closed form, and the full check clean
/// with nothing owed.
#[track_caller]
fn hollow_is(body: &Brep, face: FaceId, h: f64, profile: Profile, want: f64) -> Brep {
    let doc = doc();
    let mut plain = PlainCx::new();
    let done = dome(
        body,
        face,
        mm(h),
        DomeShape::Inward(profile),
        &mut plain.cx(&doc),
    )
    .unwrap();
    assert!(done.report.warnings.is_empty(), "{h}: {:?}", done.report);
    assert!(done.body.noted().is_empty(), "{h}");
    volume_is(&done.body, want);
    let found = scx_check::check(&done.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(found.class, Class::Solid);
    assert!(found.is_clean() && found.is_proved(), "{h}: {found:?}");
    done.body
}

/// The face an inward dome is refused for.
#[track_caller]
fn reached(body: &Brep, face: FaceId, h: f64, profile: Profile) -> FaceId {
    match run(body, face, h, DomeShape::Inward(profile)) {
        Err(LocalError::Refused(LocalRefusal::Dome(DomeRefusal::HollowReaches { face }))) => face,
        other => panic!("{h}: {other:?}"),
    }
}

/// `a` less `b`, and its planar face at the height `z`.
fn cut(a: &Brep, b: &Brep, z: f64) -> (Brep, FaceId) {
    let doc = doc();
    let body = scx_boolean::boolean(
        a,
        b,
        scx_boolean::BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let top = body
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.bounding_box().is_some_and(|b| b.min().z > z - 0.1)
        })
        .unwrap()
        .id();
    (body, top)
}

/// A cylinder of radius 10 and height 20 on z = 0.
fn a_tall_cylinder() -> scx_make::Made<scx_make::CylinderFaces> {
    cylinder(&plain(), mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc())).unwrap()
}

/// scx issue 3411. The cylinder has the volume 2000 pi; the half ellipsoid takes
/// `2/3 pi r^2 h = 200 pi h / 3` off, the spherical cap `pi h (3 r^2 + h^2) / 6`.
#[test]
fn a_cylinder_is_hollowed_by_the_closed_forms() {
    let c = a_tall_cylinder();
    for h in [1.0, 5.0, 9.0] {
        let made = hollow_is(
            &c.body,
            c.faces.top,
            h,
            Profile::Elliptical,
            PI * (2000.0 - 200.0 * h / 3.0),
        );
        // the wall, the bottom and one cap face, whose apex is h below the top
        assert_eq!(made.faces().len(), 3);
        assert!(
            made.vertices()
                .any(|v| (v.point() - Point3::new(0.0, 0.0, 20.0 - h)).length() < 1e-12)
        );
        hollow_is(
            &c.body,
            c.faces.top,
            h,
            Profile::Spherical,
            PI * (2000.0 - h * (300.0 + h * h) / 6.0),
        );
    }
}

/// A block 40 x 30 x 20 on z = 0 whose upright edges are rounded by 5, its top and the top's area,
/// `1200 - (4 - pi) 25`.
fn a_rounded_block() -> (Brep, FaceId, f64) {
    let q = |x: f64, y: f64, from: f64| quarter([x, y], 5.0, from);
    let l = |a: [f64; 2], b: [f64; 2]| Segment::line(p(a[0], a[1]), p(b[0], b[1]));
    let (body, top) = prism(
        vec![
            l([-15.0, -15.0], [15.0, -15.0]),
            q(15.0, -10.0, -FRAC_PI_2),
            l([20.0, -10.0], [20.0, 10.0]),
            q(15.0, 10.0, 0.0),
            l([15.0, 15.0], [-15.0, 15.0]),
            q(-15.0, 10.0, FRAC_PI_2),
            l([-20.0, 10.0], [-20.0, -10.0]),
            q(-15.0, -10.0, PI),
        ],
        20.0,
    );
    (body, top, 1200.0 - (4.0 - PI) * 25.0)
}

/// The hollow takes 2/3 of the top's area by its depth. The outline is smooth all round and the
/// walls are tangent to the cap at the rim; one cap face round the whole of it was undecided
/// against the four flat walls.
#[test]
fn a_rounded_block_is_hollowed_with_a_face_per_edge() {
    let (b, top, area) = a_rounded_block();
    for h in [1.0, 5.0, 9.0] {
        let made = hollow_is(
            &b,
            top,
            h,
            Profile::Elliptical,
            area * (20.0 - 2.0 * h / 3.0),
        );
        assert_eq!(made.faces().len(), 9 + 8);
    }
    // outward the cap is one face, as before
    let raised = run(&b, top, 5.0, outward()).unwrap();
    assert_eq!(raised.faces().len(), 9 + 1);
}

/// A cross of two bars 30 x 10, which its centre sees round but which is not convex: each wall is as
/// wide as its edge of the top, so the hollow meets it there alone. Its area is 300 + 300 - 100.
#[test]
fn a_cross_is_hollowed_though_it_is_not_convex() {
    let (b, top) = prism(
        polygon(&[
            [5.0, 5.0],
            [5.0, 15.0],
            [-5.0, 15.0],
            [-5.0, 5.0],
            [-15.0, 5.0],
            [-15.0, -5.0],
            [-5.0, -5.0],
            [-5.0, -15.0],
            [5.0, -15.0],
            [5.0, -5.0],
            [15.0, -5.0],
            [15.0, 5.0],
        ]),
        20.0,
    );
    for h in [2.0, 15.0] {
        let made = hollow_is(
            &b,
            top,
            h,
            Profile::Elliptical,
            500.0 * (20.0 - 2.0 * h / 3.0),
        );
        assert_eq!(made.faces().len(), 13 + 12);
    }
}

/// A block of the size `size` with its lowest corner at `corner`.
fn block_at(corner: [f64; 3], size: [f64; 3]) -> Brep {
    let at = Frame::new(
        Point3::from_array(corner),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    block(&at, size.map(mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// A shaft end with a flat: a cylinder of radius 10 and height 40, cut away past x = 6 down to
/// z = 25. Its top is a D, and below the flat the round wall goes further round than its arc at the
/// top, so that wall is not settled by its edge, and the cap is tangent to it. The cut takes the
/// segment `100 acos(0.6) - 48` off the disc. The depth 18 is deeper than the flat.
#[test]
fn a_shaft_end_with_a_flat_is_hollowed() {
    let shaft = cylinder(&plain(), mm(10.0), mm(40.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let past = block_at([6.0, -20.0, 25.0], [20.0, 40.0, 30.0]);
    let (b, top) = cut(&shaft.body, &past, 40.0);
    let segment = 100.0 * 0.6_f64.acos() - 48.0;
    let area = 100.0 * PI - segment;
    for h in [5.0, 14.0, 18.0] {
        hollow_is(
            &b,
            top,
            h,
            Profile::Elliptical,
            4000.0 * PI - 15.0 * segment - 2.0 * area * h / 3.0,
        );
    }
}

/// A saucer: a flat top of radius 10, a cone out to the radius 30 and 2 down, and a cone back to a
/// point 1 lower. Its volume is `2 pi (100 + 300 + 900) / 3 + 300 pi = 3500 pi / 3`. A hollow of the
/// depth 30 would take `2000 pi` off, more than there is. It goes out through the lower cone near
/// the axis, and the points the cones are asked by are far out, so what is found is that the
/// body made would be inside out.
#[test]
fn a_hollow_larger_than_the_body_is_refused_by_name() {
    let saucer = scx_make::revolve(
        &region(polygon(&[[0.0, 0.0], [30.0, 1.0], [10.0, 3.0], [0.0, 3.0]])),
        &plain(),
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    volume_is(&saucer, 3500.0 * PI / 3.0);
    let top = saucer
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(_)))
        .unwrap()
        .id();
    let at = |h: f64| run(&saucer, top, h, DomeShape::Inward(Profile::Elliptical)).err();
    let is = |refusal| Some(LocalError::Refused(LocalRefusal::Dome(refusal)));
    assert_eq!(at(30.0), is(DomeRefusal::HollowLeaves));
    // through the lower cone, with more left than is taken: by the face
    let through = reached(&saucer, top, 5.0, Profile::Elliptical);
    assert_ne!(through, top);
}

/// At the depths 15 and 19 of 20 the full check doesn't tell the cap from the walls it is tangent to
/// (scx issue 3836).
/// They stand under the outline, where the hollow is inside it at every depth, so nothing is owed.
#[test]
fn a_deep_hollow_between_upright_walls_owes_nothing() {
    let (b, top, area) = a_rounded_block();
    let doc = doc();
    for h in [15.0, 19.0] {
        let done = dome(
            &b,
            top,
            mm(h),
            DomeShape::Inward(Profile::Elliptical),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        volume_is(&done.body, area * (20.0 - 2.0 * h / 3.0));
        assert!(done.report.warnings.is_empty(), "{h}");
        assert!(done.body.noted().is_empty(), "{h}");
    }
}

/// A frustum 0.1 wide at its top has no room for the strip along the outline, so the hollow is not
/// told from the wall that leans in under it: the body is made, right by its volume, and owes the
/// question, on itself and in the report.
#[test]
fn a_hollow_not_told_from_its_wall_owes_the_question() {
    let k = scx_make::cone(
        &plain(),
        [mm(0.0825), mm(0.1)],
        mm(0.2),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let doc = doc();
    let h = 0.05;
    let done = dome(
        &k.body,
        k.faces.top.unwrap(),
        mm(h),
        DomeShape::Inward(Profile::Spherical),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let whole = 0.2 * PI * (0.01 + 0.00825 + 0.006_806_25) / 3.0;
    volume_is(&done.body, whole - PI * h * (0.03 + h * h) / 6.0);
    assert!(!done.report.warnings.is_empty());
    assert!(!done.body.noted().is_empty());
}

/// Where the elliptical cap would bend tighter than the resolution it is refused: `h^2 / 10` at the
/// cylinder's rim, `h^2 / 25` at the corners of the block 40 x 30, which are 25 from its centre. A
/// radius of exactly the resolution stays.
#[test]
fn a_hollow_that_bends_tighter_than_the_resolution_is_refused() {
    let ell = DomeShape::Inward(Profile::Elliptical);
    let tight = Some(LocalError::Refused(LocalRefusal::Dome(
        DomeRefusal::HollowTooTight,
    )));
    let c = a_tall_cylinder();
    assert_eq!(run(&c.body, c.faces.top, 0.0099, ell).err(), tight);
    for h in [0.01, 0.0101] {
        volume_is(
            &run(&c.body, c.faces.top, h, ell).unwrap(),
            PI * (2000.0 - 200.0 * h / 3.0),
        );
    }
    let b = block_at([-20.0, -15.0, 0.0], [40.0, 30.0, 20.0]);
    let top = b
        .faces()
        .find(|f| f.bounding_box().is_some_and(|b| b.min().z > 19.9))
        .unwrap()
        .id();
    assert_eq!(run(&b, top, 0.0158, ell).err(), tight);
    hollow_is(
        &b,
        top,
        0.0159,
        Profile::Elliptical,
        1200.0 * (20.0 - 0.0106),
    );
}

/// A floor of exactly the resolution stays; one thinner is refused by the face.
#[test]
fn a_floor_of_exactly_the_resolution_stays_under_a_hollow() {
    let c = a_tall_cylinder();
    let h = 20.0 - 1e-5;
    let made = hollow_is(
        &c.body,
        c.faces.top,
        h,
        Profile::Elliptical,
        PI * (2000.0 - 200.0 * h / 3.0),
    );
    assert_eq!(made.faces().len(), 3);
    for h in [20.0 - 0.999e-5, 20.0 - 9e-6] {
        assert_eq!(
            reached(&c.body, c.faces.top, h, Profile::Elliptical),
            c.faces.bottom
        );
    }
    // turned off every axis, where the same floor is a rounding over or under it
    let turn = Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let doc = doc();
    let mut d = c.body.edit();
    d.transform(&turn, &doc).unwrap();
    let turned = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let shape = DomeShape::Inward(Profile::Elliptical);
    let done = dome(
        &turned,
        c.faces.top,
        mm(h),
        shape,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    volume_is(&done.body, PI * (2000.0 - 200.0 * h / 3.0));
    assert!(done.report.warnings.is_empty());
    assert!(done.report.work < 10_000, "{}", done.report.work);
    assert_eq!(
        reached(&turned, c.faces.top, 20.0 - 9e-6, Profile::Elliptical),
        c.faces.bottom
    );
}

/// A bore whose top is the resolution below the hollow, on the body as made and turned: the search
/// has a share of the budget and ends with it, so the body is made, and owes the question where the
/// share didn't tell.
#[test]
fn a_bore_the_resolution_below_a_hollow_ends_the_search() {
    let c = a_tall_cylinder();
    let along = Frame::new(
        Point3::new(-20.0, 0.0, 12.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let bore = cylinder(&along, mm(2.0), mm(40.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let (body, top) = cut(&c.body, &bore.body, 20.0);
    let turn = Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let doc = doc();
    let mut d = body.edit();
    d.transform(&turn, &doc).unwrap();
    let turned = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let h = 6.0 - 1e-5;
    let shape = DomeShape::Inward(Profile::Elliptical);
    for b in [&body, &turned] {
        let done = dome(b, top, mm(h), shape, &mut PlainCx::new().cx(&doc)).unwrap();
        volume_is(&done.body, volume(b) - PI * 200.0 * h / 3.0);
        assert!(done.report.work < 2_500_000, "{}", done.report.work);
        for thinner in [6.0 - 9e-6, 6.0] {
            assert_ne!(reached(b, top, thinner, Profile::Elliptical), top);
        }
    }
}

/// An outline of four cubics, smooth all round, and its area by Green's formula: `(x y' - y x') / 2`
/// has the degree 5 on each, which three Gauss points integrate exactly.
fn an_egg() -> (Vec<Segment>, f64) {
    let arcs = [
        [[10.0, 0.0], [10.0, 4.5], [6.0, 7.0], [1.0, 7.0]],
        [[1.0, 7.0], [-4.0, 7.0], [-8.0, 4.5], [-8.0, 0.0]],
        [[-8.0, 0.0], [-8.0, -4.5], [-4.0, -7.0], [1.0, -7.0]],
        [[1.0, -7.0], [6.0, -7.0], [10.0, -4.5], [10.0, 0.0]],
    ];
    let mut area = 0.0;
    for q in &arcs {
        for (g, w) in [(-0.6_f64.sqrt(), 5.0), (0.0, 8.0), (0.6_f64.sqrt(), 5.0)] {
            let t = 0.5 + 0.5 * g;
            let s = 1.0 - t;
            let at = |k: usize| {
                s * s * s * q[0][k]
                    + 3.0 * s * s * t * q[1][k]
                    + 3.0 * s * t * t * q[2][k]
                    + t * t * t * q[3][k]
            };
            let slope = |k: usize| {
                3.0 * (s * s * (q[1][k] - q[0][k])
                    + 2.0 * s * t * (q[2][k] - q[1][k])
                    + t * t * (q[3][k] - q[2][k]))
            };
            area += w / 18.0 * 0.5 * (at(0) * slope(1) - at(1) * slope(0));
        }
    }
    let at = |c: [f64; 2]| p(c[0], c[1]);
    let outline = arcs
        .iter()
        .map(|q| Segment::Cubic {
            start: at(q[0]),
            c1: at(q[1]),
            c2: at(q[2]),
            end: at(q[3]),
        })
        .collect();
    (outline, area)
}

/// Spline walls stand under their own edges of the outline as flat and round ones do, so a deep
/// hollow between them owes nothing either.
#[test]
fn a_spline_outline_is_hollowed() {
    let (outline, area) = an_egg();
    let (b, top) = prism(outline, 20.0);
    let doc = doc();
    for h in [1.0, 9.0, 19.0] {
        let shape = DomeShape::Inward(Profile::Elliptical);
        let done = dome(&b, top, mm(h), shape, &mut PlainCx::new().cx(&doc)).unwrap();
        volume_is(&done.body, area * (20.0 - 2.0 * h / 3.0));
        assert!(done.report.warnings.is_empty(), "{h}");
        assert_eq!(done.body.faces().len(), 5 + 4);
    }
    assert_eq!(reached(&b, top, 20.5, Profile::Elliptical), {
        let bottom = b
            .faces()
            .find(|f| f.bounding_box().is_some_and(|b| b.max().z < 0.1));
        bottom.unwrap().id()
    });
}

/// A star of 48 points whose corners lie on circles of radius 20 and 18: neither convex nor smooth,
/// with 96 walls. Its area is `96 x 20 x 18 sin(pi / 48) / 2`.
#[test]
fn a_star_of_many_points_is_hollowed() {
    let corners: Vec<[f64; 2]> = (0..96)
        .map(|k| {
            let a = PI * f64::from(k) / 48.0;
            let r = if k % 2 == 0 { 20.0 } else { 18.0 };
            [r * a.cos(), r * a.sin()]
        })
        .collect();
    let (b, top) = prism(polygon(&corners), 20.0);
    let doc = doc();
    let shape = DomeShape::Inward(Profile::Elliptical);
    let done = dome(&b, top, mm(5.0), shape, &mut PlainCx::new().cx(&doc)).unwrap();
    let area = 48.0 * 360.0 * (PI / 48.0).sin();
    volume_is(&done.body, area * (20.0 - 10.0 / 3.0));
    assert!(done.report.warnings.is_empty());
    assert!(done.report.work < 100_000, "{}", done.report.work);
}

/// A void in the block, the box from (-2, -2, 13) to (2, 2, 15): its corners are at the depths 5
/// and 7. In the hollow of the depth 12 it lies whole, with no face crossing another; the one of
/// the depth 4 ends 1 above it.
#[test]
fn a_hollow_in_a_block_takes_in_a_void_or_clears_it() {
    let (b, _, area) = a_rounded_block();
    let at = plain().offset(13.0).unwrap();
    let at = Frame::new(
        at.origin() + Vec3::new(-2.0, -2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let void = block(
        &at,
        [mm(4.0), mm(4.0), mm(2.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let (body, top) = cut(&b, &void.body, 20.0);
    hollow_is(
        &body,
        top,
        4.0,
        Profile::Elliptical,
        area * (20.0 - 8.0 / 3.0) - 32.0,
    );
    for h in [5.0, 6.0, 12.0] {
        let face = reached(&body, top, h, Profile::Elliptical);
        let bx = body.face(face).unwrap().bounding_box().unwrap();
        assert!(bx.min().z > 12.9 && bx.max().z < 15.1, "{h}: {bx:?}");
    }
}

/// A block 20 x 30 whose wall at x = 10 has a waist: a cubic that from the rim at z = 20 goes out,
/// then in to x = 6.75, and out to 10 at z = 0. The elliptical hollow beside that wall is
/// `10 sqrt(1 - (y / h)^2)` wide at the depth y, all along it: by its depth it clears the wall by
/// more than 1, touches it, or crosses it. The touch is found from the two curves. The wall is at
/// the outline, so the touch is no crossing and only the distance tells.
#[test]
fn a_hollow_that_touches_a_waist_below_its_rim_is_refused() {
    let ends = [[10.0, 0.0], [1.0, 9.0], [14.0, 14.0], [10.0, 20.0]];
    let wall = |t: f64| -> [f64; 2] {
        let s = 1.0 - t;
        let b = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
        core::array::from_fn(|k| (0..4).map(|i| b[i] * ends[i][k]).sum())
    };
    let samples: Vec<[f64; 2]> = (1..200_000).map(|i| wall(f64::from(i) / 2e5)).collect();
    // an ellipse through (x, depth y) has the depth y / sqrt(1 - (x / 10)^2)
    let touch = samples
        .iter()
        .filter(|[x, _]| *x < 10.0 - 1e-6)
        .map(|[x, z]| (20.0 - z) / (1.0 - x * x / 100.0).sqrt())
        .fold(f64::INFINITY, f64::min);
    assert!(touch > 14.0 && touch < 19.5, "{touch}");
    let at = |i: usize| p(ends[i][0], ends[i][1]);
    let region = region(vec![
        Segment::line(p(-10.0, 0.0), at(0)),
        Segment::Cubic {
            start: at(0),
            c1: at(1),
            c2: at(2),
            end: at(3),
        },
        Segment::line(at(3), p(-10.0, 20.0)),
        Segment::line(p(-10.0, 20.0), p(-10.0, 0.0)),
    ]);
    let upright = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let vase = extrude(
        &region,
        &upright,
        Span::new(mm(0.0), mm(30.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let find = |z: f64| {
        vase.faces()
            .find(|f| {
                f.bounding_box()
                    .is_some_and(|b| (b.max().z - z).abs() < 0.1 && (b.min().z - z).abs() < 0.1)
            })
            .unwrap()
            .id()
    };
    let (top, bottom) = (find(20.0), find(0.0));
    let clear = 0.75 * touch;
    // both curves are smooth, so the nearest of the samples is the gap to far under 0.1
    let gap = samples
        .iter()
        .step_by(500)
        .filter(|[_, z]| *z < 14.0)
        .flat_map(|w| {
            (0..400).map(move |i| {
                let a = FRAC_PI_2 * f64::from(i) / 400.0;
                (w[0] - 10.0 * a.cos()).hypot(w[1] - 20.0 + clear * a.sin())
            })
        })
        .fold(f64::INFINITY, f64::min);
    assert!(gap > 1.0, "{gap}");
    hollow_is(
        &vase,
        top,
        clear,
        Profile::Elliptical,
        volume(&vase) - 400.0 * clear,
    );
    for h in [touch, touch + 0.3] {
        let face = reached(&vase, top, h, Profile::Elliptical);
        assert!(face != bottom && face != top, "{h}");
    }
}

/// The outward normal of a bottom face points down, so its hollow goes up.
#[test]
fn a_bottom_face_is_hollowed_upward() {
    let c = a_tall_cylinder();
    let made = hollow_is(
        &c.body,
        c.faces.bottom,
        5.0,
        Profile::Elliptical,
        PI * (2000.0 - 1000.0 / 3.0),
    );
    assert!(
        made.vertices()
            .any(|v| (v.point() - Point3::new(0.0, 0.0, 5.0)).length() < 1e-12)
    );
}

/// As deep as the cylinder is high the apex is on the bottom, where the full check finds nothing;
/// deeper, the bottom is in the hollow. Just short of it by less than the resolution is refused
/// too, and by ten resolutions is made.
#[test]
fn a_hollow_through_the_bottom_is_refused_by_name() {
    let c = a_tall_cylinder();
    for h in [20.0 - 5e-6, 20.0, 25.0] {
        assert_eq!(
            reached(&c.body, c.faces.top, h, Profile::Elliptical),
            c.faces.bottom
        );
    }
    let h = 20.0 - 1e-4;
    let made = run(
        &c.body,
        c.faces.top,
        h,
        DomeShape::Inward(Profile::Elliptical),
    )
    .unwrap();
    volume_is(&made, PI * (2000.0 - 200.0 * h / 3.0));
    // deeper than its radius the spherical hollow is wider than the cylinder
    for h in [11.0, 20.0, 25.0] {
        assert_eq!(
            reached(&c.body, c.faces.top, h, Profile::Spherical),
            c.faces.wall
        );
    }
}

/// A bore of radius 2 along x at z = 12: its top is 6 below the cylinder's. The hollow touches it
/// at the depth 6 and runs into it past that.
#[test]
fn a_hollow_that_reaches_a_bore_is_refused_by_name() {
    let c = a_tall_cylinder();
    let along = Frame::new(
        Point3::new(-20.0, 0.0, 12.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let bore = cylinder(&along, mm(2.0), mm(40.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let (body, top) = cut(&c.body, &bore.body, 20.0);
    hollow_is(
        &body,
        top,
        5.9,
        Profile::Elliptical,
        volume(&body) - PI * 200.0 * 5.9 / 3.0,
    );
    for h in [6.0, 7.0, 9.0, 15.0] {
        let face = reached(&body, top, h, Profile::Elliptical);
        let Some(Surface::Cylinder(wall)) = body.face(face).map(|f| f.surface().clone()) else {
            panic!("{h}: not the bore");
        };
        assert!((wall.radius().mm() - 2.0).abs() < 1e-12, "{h}");
    }
}

/// A ball of air, radius 2, its middle 6 below the top. At the depths 9 and 12 it lies whole
/// in the hollow, so that no face crosses another and only a point of it tells.
#[test]
fn a_hollow_that_takes_in_a_cavity_is_refused_by_name() {
    let c = a_tall_cylinder();
    let at = plain().offset(14.0).unwrap();
    let ball = scx_make::sphere(&at, mm(2.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let (body, top) = cut(&c.body, &ball.body, 20.0);
    hollow_is(
        &body,
        top,
        3.0,
        Profile::Elliptical,
        PI * (2000.0 - 32.0 / 3.0 - 200.0),
    );
    for h in [4.0, 6.0, 9.0, 12.0] {
        let face = reached(&body, top, h, Profile::Elliptical);
        let on = body.face(face).map(|f| f.surface().clone());
        assert!(matches!(on, Some(Surface::Sphere(_))), "{h}: {on:?}");
    }
}

/// A wall that leans in below the top, from radius 10 down to 8.25 over 20. The elliptical hollow
/// is square to the top at its rim, so it is outside the material from the start; the shallow
/// spherical one leaves the rim inside it. The frustum has the volume
/// `20 pi (100 + 82.5 + 68.0625) / 3`.
#[test]
fn a_hollow_under_a_wall_that_leans_in_is_refused_where_it_leaves_the_material() {
    let k = scx_make::cone(
        &plain(),
        [mm(8.25), mm(10.0)],
        mm(20.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let top = k.faces.top.unwrap();
    for h in [1.0, 5.0, 9.0] {
        assert_eq!(
            reached(&k.body, top, h, Profile::Elliptical),
            k.faces.wall,
            "{h}"
        );
    }
    let whole = 20.0 * PI * (100.0 + 82.5 + 68.0625) / 3.0;
    hollow_is(
        &k.body,
        top,
        5.0,
        Profile::Spherical,
        whole - PI * 5.0 * 325.0 / 6.0,
    );
}

/// At the rim the spherical cap falls away from the face at `2 atan(h / r)`, so under a wall at the
/// angle `w` to the face, measured in the material, it is right up to `h = r tan(w / 2)`. Here
/// `tan w = 20 / 1.75`, which gives the depth 9.163.
#[test]
fn a_spherical_hollow_under_a_leaning_wall_is_made_up_to_its_angle() {
    let k = scx_make::cone(
        &plain(),
        [mm(8.25), mm(10.0)],
        mm(20.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let top = k.faces.top.unwrap();
    let t = 20.0 / 1.75;
    let last = 10.0 * (f64::hypot(1.0, t) - 1.0) / t;
    assert!((last - 9.163).abs() < 1e-3);
    let whole = 20.0 * PI * (100.0 + 82.5 + 68.0625) / 3.0;
    let h = last - 0.05;
    hollow_is(
        &k.body,
        top,
        h,
        Profile::Spherical,
        whole - PI * h * (300.0 + h * h) / 6.0,
    );
    assert_eq!(
        reached(&k.body, top, last + 0.05, Profile::Spherical),
        k.faces.wall
    );
}

/// A half ball of radius 10, its flat face up. Hollowed as deep as it is round the cap lies on
/// the ball's own face, which is at the outline: nothing would be left, or a shell thinner than
/// the resolution. A shell 1e-4 deep at the bottom is refused as well: both caps are arcs through
/// the rim, `2 x 1e-4 / 20 = 1e-5` apart in angle there, so within the resolution for the first
/// millimetre. The ball has the volume `2000 pi / 3`.
#[test]
fn a_half_ball_is_hollowed_but_not_to_its_own_face() {
    let doc = doc();
    let ball = scx_make::sphere(&plain(), mm(10.0), &mut PlainCx::new().cx(&doc)).unwrap();
    let above = Frame::new(
        Point3::new(-20.0, -20.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let half = block(
        &above,
        [mm(40.0), mm(40.0), mm(20.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let (body, top) = cut(&ball.body, &half.body, 0.0);
    hollow_is(
        &body,
        top,
        5.0,
        Profile::Elliptical,
        PI * (2000.0 - 1000.0) / 3.0,
    );
    for h in [5.0, 9.0] {
        hollow_is(
            &body,
            top,
            h,
            Profile::Spherical,
            PI * (2000.0 / 3.0 - h * (300.0 + h * h) / 6.0),
        );
    }
    for profile in [Profile::Elliptical, Profile::Spherical] {
        for h in [10.0 - 1e-4, 10.0 - 5e-6, 10.0, 11.0] {
            let face = reached(&body, top, h, profile);
            assert!(face != top, "{h} {profile:?}");
        }
    }
}

/// The refusals an outward dome has stand inward too.
#[test]
fn an_inward_dome_takes_the_same_heights_and_outlines() {
    let (b, top) = the_block();
    for (h, profile, why) in [
        (0.0, Profile::Elliptical, DomeRefusal::NonPositiveHeight),
        (-1.0, Profile::Elliptical, DomeRefusal::NonPositiveHeight),
        (f64::NAN, Profile::Elliptical, DomeRefusal::NonFiniteHeight),
        (4.0, Profile::Spherical, DomeRefusal::SphericalNeedsCircle),
    ] {
        assert_eq!(
            run(&b, top, h, DomeShape::Inward(profile)).err(),
            Some(LocalError::Refused(LocalRefusal::Dome(why)))
        );
    }
}

/// Research 78's LO9 note 23: the cap face is a NURBS face whose outline edges are iso-lines
/// and whose top is a pole. `scx_make::face` (`MK15b`) takes the cap's own surface over its whole
/// domain, with the pole as a collapsed edge, and makes the same face: one more face's worth of
/// proof that the dome's faces are ordinary faces of their surface.
#[test]
fn the_cap_face_is_what_make_builds_on_its_surface_with_its_pole_edge() {
    let (b, top) = the_block();
    let domed = run(&b, top, 10.0, outward()).unwrap();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let mut seen = 0;
    for cap in domed
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
    {
        let Surface::Nurbs(n) = cap.surface() else {
            unreachable!()
        };
        let rebuilt = face(
            cap.surface(),
            &Bound::Box(n.domain()),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        let sheet = &rebuilt.body;
        assert_eq!((sheet.vertices().len(), sheet.edges().len()), (3, 4));
        let poles = sheet
            .edges()
            .filter(|e| *e.shape() == EdgeShape::Collapsed)
            .count();
        assert_eq!(poles, 1);
        let own = face_area(cap, accuracy, &mut scratch, &mut Budget::unlimited(), &stop)
            .unwrap()
            .value;
        let made = face_area(
            sheet.face(rebuilt.faces).unwrap(),
            accuracy,
            &mut scratch,
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap()
        .value;
        assert!((own - made).abs() <= own * 1e-9, "{own} vs {made}");
        seen += 1;
    }
    assert_eq!(seen, 4);
}

// #743: the half arcs have two knot spans each. Drawing the same
// ellipse in four pieces must not change the radius verdict.
fn ellipse_region(x: f64, a: f64, b: f64, quarters: bool) -> Region {
    let ends = if quarters {
        vec![p(x + a, 0.), p(x, b), p(x - a, 0.), p(x, -b)]
    } else {
        vec![p(x + a, 0.), p(x - a, 0.)]
    };
    region(
        ends.iter()
            .zip(ends.iter().cycle().skip(1))
            .map(|(&start, &end)| Segment::Ellipse {
                start,
                end,
                centre: p(x, 0.),
                major: scx_num::vector2d::Vec2::new(a, 0.),
                ratio: b / a,
                sense: Sense::Forward,
            })
            .collect(),
    )
}

#[track_caller]
fn full_solid(body: &Brep, cx: &mut Cx<'_>) {
    let report = scx_check::check(body, cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid);
    assert!(report.is_clean(), "{report:?}");
}

#[test]
fn resolved_ellipse_profiles_and_shallow_domes() {
    let document = doc();
    for proofs in scx_brep::op::Proofs::ALL {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&document, &settings, &mut scratch, &stop, &NoTrace);
        for (a, b) in [
            (100., 1.2),
            (100., 1.05),
            (100., 0.95),
            (100., 0.5),
            (100., 0.1),
            (10., 0.11),
            (10., 0.09),
            (1000., 11.),
            (1000., 9.),
        ] {
            for quarters in [false, true] {
                let body = extrude(
                    &ellipse_region(0., a, b, quarters),
                    &plain(),
                    Span::new(mm(0.), mm(5.)),
                    &mut cx,
                )
                .unwrap()
                .body;
                volume_is(&body, 5. * PI * a * b);
                full_solid(&body, &mut cx);
            }
        }
        for (r, h) in [(5., 0.06), (5., 0.04), (50., 0.6), (50., 0.4), (50., 0.1)] {
            let rod = cylinder(&plain(), mm(r), mm(10.), &mut cx).unwrap();
            let body = dome(&rod.body, rod.faces.top, mm(h), outward(), &mut cx)
                .unwrap()
                .body;
            volume_is(&body, PI * r * r * (10. + 2. * h / 3.));
            full_solid(&body, &mut cx);
        }
        // Pappus: section area pi*a*b travelling a circle of radius 150.
        let turned = scx_make::revolve(
            &ellipse_region(150., 100., 0.95, false),
            &plain(),
            scx_make::Turn::Full,
            &mut cx,
        )
        .unwrap()
        .body;
        volume_is(&turned, 2. * PI * PI * 150. * 100. * 0.95);
        full_solid(&turned, &mut cx);
    }
}

#[test]
fn an_unresolved_ellipse_tip_stays_a_radius_fault() {
    let document = doc();
    let mut plain_cx = PlainCx::new();
    let mut cx = plain_cx.cx(&document);
    // 0.02² / 100 = 4e-6 mm, below the body's 1e-5 mm.
    let body = extrude(
        &ellipse_region(0., 100., 0.02, false),
        &plain(),
        Span::new(mm(0.), mm(5.)),
        &mut cx,
    )
    .unwrap()
    .body;
    let report = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
    assert!(
        report.list.iter().any(|f| matches!(
            f,
            scx_check::Finding::CurveShape {
                test: scx_curve::ShapeTest::Radius,
                ..
            }
        )),
        "{report:?}"
    );
}

/// `body` with a loose edge from `a` to `b` and a loose vertex at `v`, in its material.
fn with_loose(body: &Brep, line: Option<[[f64; 3]; 2]>, v: Option<[f64; 3]>) -> Brep {
    let doc = doc();
    let mut d = body.edit();
    let region = body.regions().find(|r| r.is_solid()).unwrap().id();
    let mut shell = ShellRecord::new(region);
    if let Some(ends) = line {
        let [a, b] = ends.map(Point3::from_array);
        let l = Line::through(a, b).unwrap();
        let ends = ends.map(|p| {
            d.add_vertex(VertexRecord::new(Point3::from_array(p)))
                .unwrap()
        });
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let shape = EdgeShape::Curve {
            curve: Curve::Line(l),
            interval: over,
        };
        shell
            .wires
            .push(d.add_edge(EdgeGeom::new(shape, ends)).unwrap());
    }
    if let Some(p) = v {
        let v = d
            .add_vertex(VertexRecord::new(Point3::from_array(p)))
            .unwrap();
        shell.lone_vertices.push(v);
    }
    d.add_shell(shell).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// Loose edges and vertices in the material of the cylinder. The hollow of the depth `h` has its
/// lowest point at `20 - h` on the axis and its cap at the depth `h sqrt(3) / 2` over the radius 5.
#[test]
fn a_loose_edge_or_vertex_in_the_hollow_is_refused_by_name() {
    let c = a_tall_cylinder();
    let ell = DomeShape::Inward(Profile::Elliptical);
    let volume_at = |h: f64| PI * (2000.0 - 200.0 * h / 3.0);
    // level at z = 14, from the axis to the radius 5; the middle one is under the hollow of the
    // depth 6.1 and one end in it
    let level = with_loose(&c.body, Some([[0.0, 0.0, 14.0], [5.0, 0.0, 14.0]]), None);
    volume_is(&run(&level, c.faces.top, 5.9, ell).unwrap(), volume_at(5.9));
    for h in [6.0, 6.1, 9.0, 15.0] {
        let got = run(&level, c.faces.top, h, ell).err();
        assert!(
            matches!(
                got,
                Some(LocalError::Refused(LocalRefusal::Dome(
                    DomeRefusal::HollowReachesEdge { .. }
                )))
            ),
            "{h}: {got:?}"
        );
    }
    let point = with_loose(&c.body, None, Some([5.0, 0.0, 14.0]));
    // the cap comes to it at the depth 12 / sqrt(3)
    let at = 12.0 / 3.0_f64.sqrt();
    volume_is(
        &run(&point, c.faces.top, at - 0.05, ell).unwrap(),
        volume_at(at - 0.05),
    );
    for h in [at, at + 1e-6, at + 0.05, 15.0] {
        let got = run(&point, c.faces.top, h, ell).err();
        assert!(
            matches!(
                got,
                Some(LocalError::Refused(LocalRefusal::Dome(
                    DomeRefusal::HollowReachesVertex { .. }
                )))
            ),
            "{h}: {got:?}"
        );
    }
}

/// A block bevelled past one corner of its top, `x + y + (20 - z) / 4 = 20` through (10, 10, 20):
/// the bevel has only that corner of the outline. An elliptical hollow, square to the top there, is
/// outside the bevel from the corner on.
#[test]
fn a_bevel_from_a_corner_of_the_outline_is_asked_too() {
    let n = Vec3::new(1.0, 1.0, -0.25);
    let n = *n.normalized().unwrap();
    let x = *n.cross(Vec3::new(0.0, 0.0, 1.0)).normalized().unwrap();
    let corner = Point3::new(10.0, 10.0, 20.0);
    let frame = Frame::new(corner - x * 50.0 - n.cross(x) * 50.0, n, x).unwrap();
    let past = block(
        &frame,
        [100.0, 100.0, 50.0].map(mm),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let (b, top) = cut(&block_at([-10.0, -10.0, 0.0], [20.0; 3]), &past, 20.0);
    let bevel = reached(&b, top, 5.0, Profile::Elliptical);
    assert!(b.face(bevel).unwrap().uses().all(|u| {
        !b.face(top)
            .unwrap()
            .uses()
            .any(|t| t.edge().id() == u.edge().id())
    }));
}

/// The stop and a short budget end an inward dome as themselves, never as a refusal of the shape or
/// a body that owes the question. The waist's walls are searched, so every step is reached.
#[test]
fn a_stop_and_a_short_budget_end_an_inward_dome_as_such() {
    let k = scx_make::cone(
        &plain(),
        [mm(8.25), mm(10.0)],
        mm(20.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let top = k.faces.top.unwrap();
    let doc = doc();
    let sph = DomeShape::Inward(Profile::Spherical);
    let with = |limit: u64, stopped: bool| {
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let settings = Settings::new().with_budget(limit);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        dome(&k.body, top, mm(5.0), sph, &mut cx)
    };
    assert!(matches!(
        with(u64::MAX, true).err(),
        Some(LocalError::Stopped)
    ));
    let full = with(u64::MAX, false).unwrap();
    assert!(full.report.warnings.is_empty());
    for limit in [1, 10, 100, 1_000, 10_000] {
        match with(limit, false) {
            Ok(d) => assert!(d.report.warnings.is_empty(), "{limit}"),
            Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}"),
        }
    }
}

/// How thin a floor may be says nothing of where the body stands: the cylinder moved sideways as far
/// as 1e8 keeps a floor of exactly the resolution with its pole there, clean under the full check, and
/// is refused by a floor a ten thousandth thinner.
#[test]
fn a_floor_is_as_thin_wherever_the_body_stands() {
    let doc = doc();
    let shape = DomeShape::Inward(Profile::Elliptical);
    for at in [0.0_f64, 1e5, 1e7, 1e8, -1e8] {
        for along in [[1.0, 0.0], [0.0, 1.0], [1.0, 1.0]] {
            // past 1e8 the edit of any dome, an outward one too, owes something of its own
            if at.abs() > 1e7 && along == [1.0, 1.0] {
                continue;
            }
            let base = Point3::new(at * along[0], at * along[1], 0.0);
            let frame =
                Frame::new(base, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
            let c = cylinder(&frame, mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc)).unwrap();
            let top = c.faces.top;
            let done = dome(
                &c.body,
                top,
                mm(20.0 - 1e-5),
                shape,
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap();
            assert!(done.report.warnings.is_empty(), "{base:?}");
            let pole = done.body.vertices().map(|v| v.point().z);
            let pole = pole.filter(|z| *z > 1e-7).fold(f64::INFINITY, f64::min);
            assert!((pole - 1e-5).abs() < 1e-14, "{base:?}: {pole}");
            if along == [1.0, 0.0] && (at == 0.0 || at == 1e8) {
                let found = scx_check::check(&done.body, &mut PlainCx::new().cx(&doc), Scope::Full);
                let found = found.unwrap();
                assert_eq!(found.class, Class::Solid);
                assert!(found.is_clean(), "{base:?}: {found:?}");
            }
            for thinner in [0.9999, 0.99, 0.9, 0.5] {
                let h = 20.0 - thinner * 1e-5;
                assert_eq!(
                    reached(&c.body, top, h, Profile::Elliptical),
                    c.faces.bottom,
                    "{thinner} at {base:?}"
                );
            }
        }
    }
}

/// A loose edge and a loose vertex are asked as a floor is, wherever the body stands: at the
/// resolution under the hollow they stay with nothing owed, and a ten thousandth nearer they are
/// refused.
#[test]
fn what_lies_loose_under_a_hollow_is_as_near_wherever_the_body_stands() {
    let doc = doc();
    for at in [0.0, 1e3, 1e5, 1e7, 1e8] {
        let base = Point3::new(at, 0.0, 0.0);
        let frame = Frame::new(base, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let c = cylinder(&frame, mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc)).unwrap();
        let bodies = [
            with_loose(&c.body, None, Some([at, 0.0, 10.0])),
            with_loose(&c.body, Some([[at, 0.0, 10.0], [at, 0.0, 5.0]]), None),
            with_loose(
                &c.body,
                Some([[at - 4.0, 0.0, 10.0], [at + 3.0, 0.0, 10.0]]),
                None,
            ),
        ];
        for (i, body) in bodies.iter().enumerate() {
            for profile in [Profile::Elliptical, Profile::Spherical] {
                let ask = |f: f64| {
                    let (h, shape) = (mm(10.0 - f * 1e-5), DomeShape::Inward(profile));
                    dome(body, c.faces.top, h, shape, &mut PlainCx::new().cx(&doc))
                };
                assert!(ask(1.0).unwrap().report.warnings.is_empty(), "{i} at {at}");
                for f in [0.9999, 0.99, 0.9] {
                    let got = ask(f).err();
                    assert!(
                        matches!(
                            got,
                            Some(LocalError::Refused(LocalRefusal::Dome(
                                DomeRefusal::HollowReachesEdge { .. }
                                    | DomeRefusal::HollowReachesVertex { .. }
                            )))
                        ),
                        "{f} of {i} at {at}: {got:?}"
                    );
                }
            }
        }
    }
}

/// A floor stored as a spline is as thin as the plane it copies, wherever the body stands.
#[test]
fn a_floor_stored_as_a_spline_is_as_thin_as_a_plane() {
    let doc = doc();
    let shape = DomeShape::Inward(Profile::Elliptical);
    for at in [0.0, 1e5, 1e7] {
        let body = block_at([at - 10.0, -10.0, 0.0], [20.0; 3]);
        let level = |z: f64| {
            let on = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z == z);
            body.faces().find(on).unwrap().id()
        };
        let (top, bottom) = (level(20.0), level(0.0));
        let copy = crate::common::with_nurbs_image(&body, bottom);
        for body in [&body, &copy] {
            let h = mm(20.0 - 1e-5);
            let done = dome(body, top, h, shape, &mut PlainCx::new().cx(&doc)).unwrap();
            assert!(done.report.warnings.is_empty(), "{at}");
            for f in [0.9999, 0.9] {
                let h = 20.0 - f * 1e-5;
                assert_eq!(
                    reached(body, top, h, Profile::Elliptical),
                    bottom,
                    "{f} at {at}"
                );
            }
        }
    }
}

/// `body` with its face `f` on the same surface, written from an origin `by` further on.
fn written_from(body: &Brep, f: FaceId, by: Vec3) -> Brep {
    let doc = doc();
    let moved = |g: &Frame| Frame::from_axes(g.origin() + by, *g.x(), *g.z()).unwrap();
    let surface = match body.face(f).unwrap().surface() {
        Surface::Plane(s) => Surface::Plane(scx_surface::Plane::new(moved(s.frame()))),
        Surface::Cylinder(s) => {
            let s = scx_surface::Cylinder::new(moved(s.frame()), s.radius(), s.sense());
            Surface::Cylinder(s.unwrap())
        }
        _ => panic!("a plane or a cylinder"),
    };
    let mut d = body.edit();
    d.face_mut(f).unwrap().surface = surface;
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    d.write_pcurves_fitting(f, &doc, scx_brep::op::Proofs::Prove, &mut budget, &stop)
        .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The cylinder of radius 10 and height 20 along `z`.
fn a_cylinder_along(z: [f64; 3]) -> (scx_make::Made<scx_make::CylinderFaces>, Frame) {
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::from_array(z),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let frame = frame.unwrap();
    let c = cylinder(&frame, mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc())).unwrap();
    (c, frame)
}

/// What a hollow down to `f` resolutions over the depth `whole` says: made and nothing owed, made and
/// owed, or refused for reaching something.
fn said(body: &Brep, top: FaceId, whole: f64, f: f64) -> &'static str {
    let shape = DomeShape::Inward(Profile::Elliptical);
    let h = mm(whole - f * 1e-5);
    match dome(body, top, h, shape, &mut PlainCx::new().cx(&doc())) {
        Ok(d) if d.report.warnings.is_empty() => "made",
        Ok(_) => "owed",
        Err(LocalError::Refused(LocalRefusal::Dome(
            DomeRefusal::HollowReaches { .. } | DomeRefusal::HollowReachesEdge { .. },
        ))) => "refused",
        Err(e) => panic!("{e:?}"),
    }
}

/// How thin a floor may be says nothing of where on it the origin of its plane stands: the solid is
/// the same. Moved where the plane's normal has no part, the stored plane is the same to the bit, and
/// so is every answer, as far as 1e8 off.
#[test]
fn a_floor_is_as_thin_however_its_plane_is_written() {
    for (z, along) in [
        ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        ([0.0, 0.0, 1.0], [0.0, 1.0, 0.0]),
        ([0.0, 0.3, 1.0], [1.0, 0.0, 0.0]),
        ([0.0, 1.0, -0.3], [1.0, 0.0, 0.0]),
    ] {
        let (c, frame) = a_cylinder_along(z);
        for by in [0.0, 1e6, 1e8, -1e8] {
            let body = written_from(&c.body, c.faces.bottom, Vec3::from_array(along) * by);
            let what = format!("{z:?} written {by} along {along:?}");
            let got = [1.0, 0.99999, 0.995, 0.5].map(|f| said(&body, c.faces.top, 20.0, f));
            assert_eq!(got, ["made", "refused", "refused", "refused"], "{what}");
            let h = 20.0 - 0.99999e-5;
            let floor = reached(&body, c.faces.top, h, Profile::Elliptical);
            assert_eq!(floor, c.faces.bottom, "{what}");
            let made = run(
                &body,
                c.faces.top,
                20.0 - 1e-5,
                DomeShape::Inward(Profile::Elliptical),
            )
            .unwrap();
            let up = |p: Point3| frame.to_local(p).z;
            let pole = made.vertices().map(|v| up(v.point()));
            let pole = pole.filter(|z| *z > 1e-7).fold(f64::INFINITY, f64::min);
            assert!((pole - 1e-5).abs() < 1e-13, "{what}: {pole}");
            let found = scx_check::check(&made, &mut PlainCx::new().cx(&doc()), Scope::Full);
            assert!(found.unwrap().is_clean(), "{what}");
        }
    }
}

/// Along the slope of a leaning plane its origin is rounded across it too, so the stored plane itself
/// moves: 1e3 off by nothing that counts, 1e6 off by 1e-10 and 1e8 off by 1e-8. A gap that near the
/// resolution is owed then, never made without a word, and a wider one than that is told as before.
/// A straight loose edge written from far along itself, and a bore from far along its axis, are read
/// the same way.
#[test]
fn a_plane_rounded_by_its_far_origin_is_in_doubt_by_no_more() {
    let fs = [1.0, 0.99999, 0.9999, 0.9, 0.5];
    let near = ["made", "refused", "refused", "refused", "refused"];
    let far = ["owed", "owed", "refused", "refused", "refused"];
    let further = ["owed", "owed", "owed", "refused", "refused"];
    let (c, frame) = a_cylinder_along([0.0, 0.3, 1.0]);
    let slope = *frame.y();
    for (by, want) in [(1e3, near), (1e6, far), (1e8, further), (-1e8, further)] {
        let body = written_from(&c.body, c.faces.bottom, slope * by);
        let got = fs.map(|f| said(&body, c.faces.top, 20.0, f));
        assert_eq!(got, want, "the floor written {by} off");
        // a loose edge from -4 to 3 at the height 10
        let ends = [-4.0, 3.0].map(|y| frame.to_world(Point3::new(0.0, y, 10.0)));
        let line = Line::new(ends[0] + slope * by, slope).unwrap();
        let mut d = c.body.edit();
        let region = c.body.regions().find(|r| r.is_solid()).unwrap().id();
        let mut shell = ShellRecord::new(region);
        let shape = EdgeShape::Curve {
            curve: Curve::Line(line),
            interval: Extent1d::new(-by, 7.0 - by).unwrap(),
        };
        let ends = ends.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
        shell
            .wires
            .push(d.add_edge(EdgeGeom::new(shape, ends)).unwrap());
        d.add_shell(shell).unwrap();
        let body = d.finish(&doc()).map_err(|u| u.cause).unwrap().0;
        let got = fs.map(|f| said(&body, c.faces.top, 10.0, f));
        assert_eq!(got, want, "the edge written {by} off");
    }
    // a bore of radius 2 whose highest ruling is at 10
    let from = Frame::new(
        frame.to_world(Point3::new(0.0, -20.0, 8.0)),
        slope,
        *frame.x(),
    );
    let bore = cylinder(
        &from.unwrap(),
        mm(2.0),
        mm(40.0),
        &mut PlainCx::new().cx(&doc()),
    );
    let cut = scx_boolean::BooleanOp::Subtract;
    let bored = scx_boolean::boolean(
        &c.body,
        &bore.unwrap().body,
        cut,
        &mut PlainCx::new().cx(&doc()),
    );
    let bored = bored.unwrap().body;
    let of = |is: &dyn Fn(&scx_brep::Face<'_>) -> bool| bored.faces().find(is).unwrap().id();
    let wall =
        of(&|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 2.0).abs() < 0.1));
    let top = of(&|f| {
        let high = |u: scx_brep::Use<'_>| frame.to_local(u.start().point()).z > 19.0;
        matches!(f.surface(), Surface::Plane(_)) && f.uses().all(high)
    });
    // it is not refused at the resolution itself, and is below it
    for (by, f, want) in [
        (1e3, 1.0, "owed"),
        (1e3, 0.9, "refused"),
        (1e8, 0.9, "refused"),
    ] {
        let body = written_from(&bored, wall, slope * by);
        assert_eq!(said(&body, top, 10.0, f), want, "{f} from {by}");
    }
}

/// A leaning floor stored as a spline is as thin as its plane, on a net ten times as wide as the floor and
/// on one a thousand times as wide.
#[test]
fn a_leaning_floor_stored_as_a_spline_is_as_thin_as_its_plane() {
    let (c, _) = a_cylinder_along([0.0, 0.3, 1.0]);
    for pad in [1e2, 1e4] {
        let body = crate::common::with_nurbs_image_over(&c.body, c.faces.bottom, pad);
        let got = [1.0, 0.99999, 0.995].map(|f| said(&body, c.faces.top, 20.0, f));
        assert_eq!(got, ["made", "refused", "refused"], "{pad}");
    }
}

/// An upright post of `n` sides, the circle through its corners of radius 14 at z = 0 and 10 at z = 20:
/// every wall leans out below the top.
fn a_leaning_post(n: u32) -> (Brep, FaceId) {
    let ring = |r: f64, z: f64| {
        (0..n).map(move |k| {
            let a = 2.0 * PI * f64::from(k) / f64::from(n);
            Point3::new(r * a.cos(), r * a.sin(), z)
        })
    };
    let k = n as usize;
    let corners: Vec<Point3> = ring(14.0, 0.0).chain(ring(10.0, 20.0)).collect();
    let mut rings: Vec<Vec<usize>> = vec![(0..k).rev().collect(), (k..2 * k).collect()];
    rings.extend((0..k).map(|i| vec![i, (i + 1) % k, k + (i + 1) % k, k + i]));
    let body = scx_make::polyhedron(&corners, &rings, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let top = (body.faces())
        .find(|f| f.uses().all(|u| u.start().point().z > 19.0))
        .unwrap()
        .id();
    (body, top)
}

/// The work a dome reports is a budget it is made on, with the same answer, and one unit less ends as
/// an exhaustion: where nothing is searched, where the nearest face is, where the leaning walls are
/// asked for a crossing and for a way back, and where the question stays open.
#[test]
fn the_work_reported_is_enough_and_one_less_is_not() {
    let doc = doc();
    let tall = a_tall_cylinder();
    let frustum = |r: [f64; 2], h: f64| {
        let k = scx_make::cone(&plain(), r.map(mm), mm(h), &mut PlainCx::new().cx(&doc)).unwrap();
        (k.body, k.faces.top.unwrap())
    };
    let (ell, sph) = (Profile::Elliptical, Profile::Spherical);
    let of = |(body, top): (Brep, FaceId), h: f64, profile: Profile| (body, top, h, profile);
    let post = with_loose(&tall.body, Some([[4.0, 0.0, 9.0], [4.0, 0.0, 2.0]]), None);
    let cases = [
        of((tall.body, tall.faces.top), 20.0 - 1e-5, ell),
        of((post, tall.faces.top), 10.0, ell),
        of(frustum([8.25, 10.0], 20.0), 5.0, sph),
        of(frustum([0.0825, 0.1], 0.2), 0.05, sph),
        of(prism(an_egg().0, 20.0), 9.0, ell),
        of(a_leaning_post(4), 5.0, ell),
        of(a_leaning_post(7), 5.0, ell),
        of(a_leaning_post(32), 5.0, ell),
        of(a_leaning_post(128), 5.0, ell),
        of(prism(pentagon(10.0), 20.0), 5.0, ell),
    ];
    for (i, (body, top, h, profile)) in cases.iter().enumerate() {
        for shape in [DomeShape::Inward(*profile), DomeShape::Outward(*profile)] {
            let on = |limit: u64| {
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let settings = Settings::new().with_budget(limit);
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                dome(body, *top, mm(*h), shape, &mut cx)
            };
            let free = on(u64::MAX).unwrap();
            let work = free.report.work;
            assert_eq!(on(work).unwrap().report, free.report, "{i} {shape:?}");
            for less in [work - 1, work / 2, work / 10, 1, 0] {
                let kind = on(less).unwrap_err().kind();
                assert_eq!(
                    kind,
                    ErrorKind::Exhausted,
                    "{i} {shape:?}: {less} of {work}"
                );
            }
        }
    }
}

/// A post's hollow is asked against each leaning wall it comes near, and pays for what that took: four
/// times the walls cost less than eight times the work, and a wall some tens of thousands of units.
#[test]
fn leaning_walls_cost_the_work_they_took() {
    let doc = doc();
    let work = [4_u32, 7, 32, 128].map(|n| {
        let (body, top) = a_leaning_post(n);
        let shape = DomeShape::Inward(Profile::Elliptical);
        let done = dome(&body, top, mm(5.0), shape, &mut PlainCx::new().cx(&doc)).unwrap();
        assert!(done.report.warnings.is_empty(), "{n}");
        assert!(done.report.work < 50_000 * u64::from(n), "{n}");
        done.report.work
    });
    assert!(work[3] < 8 * work[2], "{work:?}");
}
