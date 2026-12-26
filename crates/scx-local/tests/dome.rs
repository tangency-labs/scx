// Written for solidcorex. Apache-2.0.
//! Domes on planar faces against their closed forms (research 78 LO9; the pin's
//! `O/dome_tests.rs`, 14 tests): a face raised into a smooth cap of height `h` whose outline
//! is the face's own edges and whose apex is `h` above the face's centroid along the outward
//! normal. The volume of a dome is `(2/3) A h` over the face's area `A`, for every star-shaped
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
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::{
    DomeRefusal, DomeShape, DomeUnsupported, LocalCause, LocalError, LocalRefusal, Profile, dome,
};
use scx_make::{Bound, Span, block, cylinder, extrude, face};
use scx_mass::{MassSpec, RelAccuracy, face_area, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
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

#[test]
fn an_inward_dome_is_not_supported_yet() {
    let (b, top) = the_block();
    let err = run(&b, top, 4.0, DomeShape::Inward(Profile::Elliptical)).err();
    assert_eq!(
        err,
        Some(LocalError::Unsupported(LocalCause::Dome(
            DomeUnsupported::Inward
        )))
    );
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
