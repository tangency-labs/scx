// Written for solidcorex. Apache-2.0.
//! FR4 (research 86 §4): gussets, judged against closed forms.
//!
//! The pin's one gusset row (`solidcore-ops` `frame_gusset`,
//! `a_supports_data_makes_it_again_and_no_material_is_refused`) is a record round trip, and
//! records are application types (86 R23). Its truths are ported as
//! [`a_support_without_material_or_with_a_bad_frame_is_refused`] (no material, and a NaN
//! number, are refused when the support is made) and [`a_support_is_its_frame_and_material`]
//! (a clone of the parts gives the same plan).
//!
//! Every number below is a closed form: the outline's area (`l1 l2 sin(phi) / 2`, less the
//! relief's `r^2 sin(phi) / 2`-style corner and the clip's two tips), the plate's volume (area
//! times thickness), the strips' places, and the refusals by what is left uncovered.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_frames::gusset::{
    Dim, Dimensions, GussetError, Placement, Support, coplanar, plan, prepare,
};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, RegionBooleanError, Segment};

fn res() -> Resolution {
    Document::default().resolution()
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Region {
    let c = [p2(x0, y0), p2(x1, y0), p2(x1, y1), p2(x0, y1)];
    Region::new(
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect(),
        Vec::new(),
        res(),
    )
    .unwrap()
}

/// The floor: the plane z = 0, normal +Z, local x = X and y = Y.
fn floor(regions: Vec<Region>) -> Support {
    let f = Frame::new(p3(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    Support::new(f, regions).unwrap()
}

/// A wall at angle `phi` from the floor's normal: normal `(sin phi, 0, cos phi)`, local x = Y.
fn wall(phi: f64, regions: Vec<Region>) -> Support {
    let n = Vec3::new(fmath::sin(phi), 0.0, fmath::cos(phi));
    let f = Frame::new(p3(0.0, 0.0, 0.0), n, Vec3::Y).unwrap();
    Support::new(f, regions).unwrap()
}

fn dims(l1: f64, l2: f64, t: f64) -> Dimensions {
    Dimensions {
        leg1: l1,
        leg2: l2,
        thickness: t,
        relief: 0.0,
        clip: 0.0,
        offset: 0.0,
    }
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(m.error.volume <= 1e-10 * m.volume.abs());
    m.volume
}

fn close(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{what}: {got} vs {want}"
    );
}

fn bounds(r: &Region) -> ([f64; 2], [f64; 2]) {
    let (mut x, mut y) = (
        [f64::INFINITY, f64::NEG_INFINITY],
        [f64::INFINITY, f64::NEG_INFINITY],
    );
    for p in r
        .outer()
        .segments()
        .iter()
        .flat_map(|s| [s.start(), s.end()])
    {
        x = [x[0].min(p.x), x[1].max(p.x)];
        y = [y[0].min(p.y), y[1].max(p.y)];
    }
    (x, y)
}

/// Floor and wall at a right angle, each a 100 x 100 square from the joint.
fn corner() -> (Support, Support) {
    (
        floor(vec![rect(0.0, 0.0, 100.0, 100.0)]),
        wall(PI / 2.0, vec![rect(0.0, 0.0, 100.0, 100.0)]),
    )
}

#[test]
fn a_support_without_material_or_with_a_bad_frame_is_refused() {
    let f = Frame::new(p3(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    assert_eq!(
        Support::new(f, Vec::new()).unwrap_err(),
        GussetError::NoMaterial
    );
    let nan = Frame::new(p3(f64::NAN, 0.0, 0.0), Vec3::Z, Vec3::X);
    assert!(nan.is_none(), "a frame at a NaN is not even made");
    let fine = Resolution::new(Length::from_mm(1e-3)).unwrap();
    let other = Region::new(
        rect(0.0, 0.0, 1.0, 1.0).outer().segments().to_vec(),
        Vec::new(),
        fine,
    )
    .unwrap();
    let e = Support::new(f, vec![rect(0.0, 0.0, 9.0, 9.0), other]).unwrap_err();
    assert!(matches!(e, GussetError::Resolution { .. }), "{e:?}");
    assert_eq!(e.name(), "resolution");
}

#[test]
fn a_support_is_its_frame_and_material() {
    let (a, b) = corner();
    let (a2, b2) = (
        Support::new(*a.frame(), a.regions().to_vec()).unwrap(),
        Support::new(*b.frame(), b.regions().to_vec()).unwrap(),
    );
    let p = plan([&a, &b], dims(60.0, 40.0, 10.0), Placement::Centre).unwrap();
    let q = plan([&a2, &b2], dims(60.0, 40.0, 10.0), Placement::Centre).unwrap();
    assert_eq!(p.profile(), q.profile());
    assert_eq!(p.strips(), q.strips());
    assert_eq!(p.frame(), q.frame());
}

fn proved(
    a: &Support,
    b: &Support,
    d: Dimensions,
    p: Placement,
) -> Result<scx_frames::gusset::Gusset, GussetError> {
    with_cx(|cx| prepare([a, b], d, p, cx))
}

/// The outline's closed-form area at dihedral `phi`: the triangle `l1 l2 sin(phi) / 2`, less
/// the relief's corner `r^2 sin(phi) / 2` and the two clipped tips `c^2 l2 sin(phi) / (2 L)`
/// and `c^2 l1 sin(phi) / (2 L)`, `L` the diagonal's length.
fn outline_area(phi: f64, l1: f64, l2: f64, r: f64, c: f64) -> f64 {
    let s = fmath::sin(phi);
    let diag = (l1 * l1 + l2 * l2 - 2.0 * l1 * l2 * fmath::cos(PI - phi)).sqrt();
    0.5 * s * (l1 * l2 - r * r - c * c * (l1 + l2) / diag)
}

#[test]
fn a_right_angle_gusset_is_the_triangle_and_stands_at_the_middle_of_the_shared_span() {
    let (a, b) = corner();
    let g = proved(&a, &b, dims(60.0, 40.0, 10.0), Placement::Centre).unwrap();
    close(g.profile().area(), 0.5 * 60.0 * 40.0, "area");
    assert_eq!(g.levels(), [-5.0, 5.0]);
    // The joint is the Y axis; the plate is square to it at y = 50 (the middle of 0..100).
    let o = g.frame().origin();
    assert!(
        o.x.abs() < 1e-12 && (o.y - 50.0).abs() < 1e-12 && o.z.abs() < 1e-12,
        "{o:?}"
    );
    assert_eq!(g.frame().z().as_vec(), Vec3::Y);
    // The strips on each support: leg 1 on the floor (x 0..60), leg 2 on the wall (its y is
    // world Z: 0..40), each 10 thick about y = 50.
    let p = plan([&a, &b], dims(60.0, 40.0, 10.0), Placement::Centre).unwrap();
    let (fx, fy) = bounds(&p.strips()[0]);
    assert_eq!((fx, fy), ([0.0, 60.0], [45.0, 55.0]));
    // On the wall, local x is world Y and local y runs along the leg.
    let (wx, wy) = bounds(&p.strips()[1]);
    assert_eq!((wx, wy), ([45.0, 55.0], [0.0, 40.0]));
}

#[test]
fn the_plate_is_the_outline_extruded_so_its_volume_is_area_times_thickness() {
    let (a, b) = corner();
    for (placement, levels) in [
        (Placement::Centre, [-4.0, 4.0]),
        (Placement::Positive, [0.0, 8.0]),
        (Placement::Negative, [-8.0, 0.0]),
    ] {
        let g = proved(&a, &b, dims(60.0, 40.0, 8.0), placement).unwrap();
        assert_eq!(g.levels(), levels);
        let plated = with_cx(|cx| {
            let plated = g.body(cx).unwrap();
            scx_check::contract(&plated.done.body, cx, Contacts::Refused).unwrap();
            plated
        });
        close(volume(&plated.done.body), 0.5 * 60.0 * 40.0 * 8.0, "volume");
    }
}

#[test]
fn relief_and_clip_remove_their_closed_form_corners() {
    let (a, b) = corner();
    for (r, c) in [(0.0, 0.0), (5.0, 0.0), (0.0, 10.0), (6.0, 12.0)] {
        let d = Dimensions {
            relief: r,
            clip: c,
            ..dims(60.0, 40.0, 10.0)
        };
        let g = proved(&a, &b, d, Placement::Centre).unwrap();
        close(
            g.profile().area(),
            outline_area(PI / 2.0, 60.0, 40.0, r, c),
            &format!("area r {r} c {c}"),
        );
        // The strips keep only what the relief and clip leave of each leg.
        let p = plan([&a, &b], d, Placement::Centre).unwrap();
        let (x, _) = bounds(&p.strips()[0]);
        assert_eq!(x, [r, 60.0 - c]);
        let (_, y) = bounds(&p.strips()[1]);
        assert_eq!(y, [r, 40.0 - c]);
    }
}

#[test]
fn a_gusset_at_sixty_degrees_has_the_dihedral_triangles_area_and_legs_on_their_planes() {
    for phi in [PI / 3.0, 2.0 * PI / 3.0, PI / 2.0, 1.1] {
        let a = floor(vec![rect(0.0, 0.0, 100.0, 100.0)]);
        let b = wall(phi, vec![rect(0.0, 0.0, 100.0, 100.0)]);
        let d = Dimensions {
            relief: 4.0,
            clip: 7.0,
            ..dims(60.0, 40.0, 10.0)
        };
        let g = proved(&a, &b, d, Placement::Centre).unwrap();
        close(
            g.profile().area(),
            outline_area(phi, 60.0, 40.0, 4.0, 7.0),
            "area",
        );
        // With no relief or clip the outline's far corners are on the legs, on their planes
        // and at the legs' lengths from the joint.
        let g = proved(&a, &b, dims(60.0, 40.0, 10.0), Placement::Centre).unwrap();
        let (f, o) = (g.frame(), g.frame().origin());
        let world = |p: Point2| o + f.x().as_vec() * p.x + f.y().as_vec() * p.y;
        let corners: Vec<Point3> = g
            .profile()
            .outer()
            .segments()
            .iter()
            .map(|s| world(s.start()))
            .collect();
        assert_eq!(corners.len(), 3);
        let on_a = corners.iter().filter(|p| p.z.abs() < 1e-9).count();
        let n2 = Vec3::new(fmath::sin(phi), 0.0, fmath::cos(phi));
        let on_b = corners
            .iter()
            .filter(|p| n2.dot(p.to_vec()).abs() < 1e-9)
            .count();
        // The joint corner is on both; each far corner on one: 2 + 2 incidences in 3 corners.
        assert_eq!((on_a, on_b), (2, 2), "{corners:?}");
        let far: Vec<f64> = corners
            .iter()
            .map(|p| p.distance(o))
            .filter(|d| *d > 1e-9)
            .collect();
        assert!(
            far.iter().any(|d| (d - 60.0).abs() < 1e-9)
                && far.iter().any(|d| (d - 40.0).abs() < 1e-9),
            "{far:?}"
        );
    }
}

#[test]
fn the_offset_and_a_narrower_shared_span_move_the_plate_along_the_joint() {
    let a = floor(vec![rect(0.0, 0.0, 100.0, 100.0)]);
    // The wall only reaches y = 20..60 along the joint: the shared span, middle y = 40.
    let b = wall(PI / 2.0, vec![rect(20.0, 0.0, 60.0, 100.0)]);
    let g = proved(&a, &b, dims(60.0, 40.0, 10.0), Placement::Centre).unwrap();
    close(g.frame().origin().y, 40.0, "middle of 20..60");
    let moved = Dimensions {
        offset: -7.5,
        ..dims(60.0, 40.0, 10.0)
    };
    let g = proved(&a, &b, moved, Placement::Centre).unwrap();
    close(g.frame().origin().y, 32.5, "offset");
}

#[test]
fn a_supports_arcs_bound_its_span_where_they_bulge_in_either_sense() {
    // A half-disc on the floor, centre (50, 0), radius 50, bulging to +y: its far edge is at
    // y = 50 where the arc's tangent is square to the joint, away from both ends.
    let o = p2(50.0, 0.0);
    let ccw = Region::new(
        vec![
            Segment::line(p2(0.0, 0.0), p2(100.0, 0.0)),
            Segment::arc(o, p2(100.0, 0.0), p2(0.0, 0.0), Sense::Forward),
        ],
        Vec::new(),
        res(),
    )
    .unwrap();
    let cw = Region::new(
        vec![
            Segment::line(p2(100.0, 0.0), p2(0.0, 0.0)),
            Segment::arc(o, p2(0.0, 0.0), p2(100.0, 0.0), Sense::Reversed),
        ],
        Vec::new(),
        res(),
    )
    .unwrap();
    let b = wall(PI / 2.0, vec![rect(0.0, 0.0, 100.0, 100.0)]);
    for half in [ccw, cw] {
        let a = floor(vec![half]);
        // Relief 15 and leg 70: the strip x 15..70, y 20..30 lies inside the disc (at y = 30 it
        // spans x 10..90).
        let d = Dimensions {
            relief: 15.0,
            ..dims(70.0, 40.0, 10.0)
        };
        let g = proved(&a, &b, d, Placement::Centre).unwrap();
        close(g.frame().origin().y, 25.0, "middle of 0..50");
    }
    // A whole circle: centre (50, 50), radius 30, spans y 20..80.
    let disc = Region::new(
        vec![Segment::circle(p2(50.0, 50.0), 30.0, Sense::Forward)],
        Vec::new(),
        res(),
    )
    .unwrap();
    let a = floor(vec![disc]);
    let e = plan([&a, &b], dims(10.0, 40.0, 10.0), Placement::Centre).unwrap();
    close(e.frame().origin().y, 50.0, "middle of 20..80");
}

#[test]
fn a_strip_off_the_material_is_refused_with_the_area_left_over() {
    let (a, b) = corner();
    // Leg 1 longer than the floor: 20 of every strip row is off the edge, 10 thick.
    let e = proved(&a, &b, dims(120.0, 40.0, 10.0), Placement::Centre).unwrap_err();
    let GussetError::Uncovered { support, area } = e else {
        panic!("{e:?}")
    };
    assert_eq!(support, 0);
    close(area, 20.0 * 10.0, "overhang");
    // The offset slides the strips off the end of the joint: 3 of the 10 thick strip on the
    // wall, 60 long.
    let d = Dimensions {
        offset: 48.0,
        ..dims(60.0, 40.0, 10.0)
    };
    let e = proved(&a, &b, d, Placement::Centre).unwrap_err();
    let GussetError::Uncovered { support, area } = e else {
        panic!("{e:?}")
    };
    assert_eq!(support, 0);
    close(area, 3.0 * 60.0, "slid off");
}

#[test]
fn a_hole_under_a_strip_is_uncovered_but_one_beside_it_is_not() {
    let hole = |cy: f64| {
        Region::new(
            rect(0.0, 0.0, 100.0, 100.0).outer().segments().to_vec(),
            vec![vec![Segment::circle(p2(30.0, cy), 4.0, Sense::Reversed)]],
            res(),
        )
        .unwrap()
    };
    let b = wall(PI / 2.0, vec![rect(0.0, 0.0, 100.0, 100.0)]);
    // The strip is x 0..60, y 45..55: a hole of radius 4 at y = 50 is wholly under it.
    let e = proved(
        &floor(vec![hole(50.0)]),
        &b,
        dims(60.0, 40.0, 10.0),
        Placement::Centre,
    )
    .unwrap_err();
    let GussetError::Uncovered { support, area } = e else {
        panic!("{e:?}")
    };
    assert_eq!(support, 0);
    assert!((area - PI * 16.0).abs() < 1e-6, "{area}");
    // At y = 80 it is clear of the strip.
    proved(
        &floor(vec![hole(80.0)]),
        &b,
        dims(60.0, 40.0, 10.0),
        Placement::Centre,
    )
    .unwrap();
}

#[test]
fn split_faces_cover_as_their_union_and_a_strip_flush_with_the_edge_is_covered() {
    // The floor in two coplanar pieces meeting at x = 30: the strip crosses their seam, and
    // reaches the far edge (leg 100 = the floor's length) exactly.
    let a = floor(vec![
        rect(0.0, 0.0, 30.0, 100.0),
        rect(30.0, 0.0, 100.0, 100.0),
    ]);
    let b = wall(PI / 2.0, vec![rect(0.0, 0.0, 100.0, 100.0)]);
    let g = proved(&a, &b, dims(100.0, 100.0, 10.0), Placement::Centre).unwrap();
    close(g.profile().area(), 5000.0, "area");
    // A gap between the pieces is a refusal: the strip crosses 4 of nothing.
    let a = floor(vec![
        rect(0.0, 0.0, 28.0, 100.0),
        rect(32.0, 0.0, 100.0, 100.0),
    ]);
    let e = proved(&a, &b, dims(100.0, 100.0, 10.0), Placement::Centre).unwrap_err();
    let GussetError::Uncovered { area, .. } = e else {
        panic!("{e:?}")
    };
    close(area, 4.0 * 10.0, "gap");
}

/// A floor with one side a cubic is valid material that the contact test does not take yet: not
/// supported, and no defect.
#[test]
fn a_support_with_a_cubic_side_is_not_supported() {
    let sides = vec![
        Segment::line(p2(0.0, 0.0), p2(100.0, 0.0)),
        Segment::line(p2(100.0, 0.0), p2(100.0, 100.0)),
        Segment::cubic(
            p2(100.0, 100.0),
            p2(70.0, 110.0),
            p2(30.0, 110.0),
            p2(0.0, 100.0),
        ),
        Segment::line(p2(0.0, 100.0), p2(0.0, 0.0)),
    ];
    let a = floor(vec![Region::new(sides, Vec::new(), res()).unwrap()]);
    let b = wall(PI / 2.0, vec![rect(0.0, 0.0, 100.0, 100.0)]);
    let e = proved(&a, &b, dims(60.0, 40.0, 10.0), Placement::Centre).unwrap_err();
    assert_eq!(e, GussetError::Region(RegionBooleanError::GeneralCurve));
    assert_eq!(e.kind(), ErrorKind::Unsupported);
}

#[test]
fn supports_with_no_joint_or_no_common_span_are_refused_by_cause() {
    let a = floor(vec![rect(0.0, 0.0, 100.0, 100.0)]);
    // Parallel, either way up.
    let up = floor(vec![rect(0.0, 0.0, 100.0, 100.0)]);
    let down = Support::new(
        Frame::new(p3(0.0, 0.0, 5.0), -Vec3::Z, Vec3::X).unwrap(),
        vec![rect(0.0, 0.0, 100.0, 100.0)],
    )
    .unwrap();
    for other in [&up, &down] {
        let e = plan([&a, other], dims(10.0, 10.0, 5.0), Placement::Centre).unwrap_err();
        assert_eq!(e, GussetError::Parallel { sine: 0.0 });
    }
    // A wall whose material is at y 200..300 shares no span with the floor's 0..100.
    let far = wall(PI / 2.0, vec![rect(200.0, 0.0, 300.0, 100.0)]);
    let e = plan([&a, &far], dims(10.0, 10.0, 5.0), Placement::Centre).unwrap_err();
    assert_eq!(e, GussetError::NoCommonSpan { shared: -100.0 });
    // A nearly parallel wall (sine 1e-9) meets the floor a long way off.
    let tilt = wall(1e-9, vec![rect(0.0, 0.0, 100.0, 100.0)]);
    let high = Support::new(
        Frame::new(p3(0.0, 0.0, 1.0), tilt.frame().z().as_vec(), Vec3::Y).unwrap(),
        vec![rect(0.0, 0.0, 100.0, 100.0)],
    )
    .unwrap();
    let e = plan([&a, &high], dims(10.0, 10.0, 5.0), Placement::Centre).unwrap_err();
    assert!(matches!(e, GussetError::JointFar { .. }), "{e:?}");
}

#[test]
fn dimensions_that_cannot_make_a_gusset_are_refused_by_name() {
    let (a, b) = corner();
    let go = |d: Dimensions| plan([&a, &b], d, Placement::Centre).unwrap_err();
    let base = dims(60.0, 40.0, 10.0);
    assert_eq!(
        go(Dimensions {
            thickness: 0.0,
            ..base
        }),
        GussetError::Dimension {
            which: Dim::Thickness,
            value: 0.0
        }
    );
    assert!(matches!(
        go(Dimensions {
            leg1: f64::NAN,
            ..base
        }),
        GussetError::Dimension {
            which: Dim::Leg1,
            ..
        }
    ));
    assert!(matches!(
        go(Dimensions {
            relief: -1.0,
            ..base
        }),
        GussetError::Dimension {
            which: Dim::Relief,
            ..
        }
    ));
    assert!(matches!(
        go(Dimensions {
            offset: 2e6,
            ..base
        }),
        GussetError::Dimension {
            which: Dim::Offset,
            ..
        }
    ));
    // Relief and clip eat the 40 leg: 25 + 15.
    assert_eq!(
        go(Dimensions {
            relief: 25.0,
            clip: 15.0,
            ..base
        }),
        GussetError::Consumed { leg: 2, left: 0.0 }
    );
    // A clip of 75 on legs of 100: each leg keeps 25, but 2 x 75 is past the diagonal 141.4.
    let e = plan(
        [&a, &b],
        Dimensions {
            clip: 75.0,
            ..dims(100.0, 100.0, 10.0)
        },
        Placement::Centre,
    )
    .unwrap_err();
    assert!(matches!(e, GussetError::ClipTooLong { .. }), "{e:?}");
    // Supports at different resolutions.
    let fine = Resolution::new(Length::from_mm(1e-3)).unwrap();
    let other = floor(vec![
        Region::new(
            rect(0.0, 0.0, 100.0, 100.0).outer().segments().to_vec(),
            Vec::new(),
            fine,
        )
        .unwrap(),
    ]);
    assert!(matches!(
        plan([&other, &b], base, Placement::Centre).unwrap_err(),
        GussetError::Resolution { .. }
    ));
}

#[test]
fn coplanar_faces_are_within_the_resolution_over_their_size_and_pick_projects_square() {
    let z = res().zone().mm();
    let f = Frame::new(p3(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let same = Frame::new(p3(5.0, 7.0, 0.0), Vec3::Z, Vec3::Y).unwrap();
    coplanar(&f, &same, 1000.0, res()).unwrap();
    let raised = Frame::new(p3(5.0, 7.0, 2.0 * z), Vec3::Z, Vec3::Y).unwrap();
    let e = coplanar(&f, &raised, 10.0, res()).unwrap_err();
    assert!(
        matches!(e, GussetError::NotCoplanar { deviation } if (deviation - 2.0 * z).abs() < 1e-15)
    );
    // A tilt of 1e-3 over 10 mm is 1e-2 off.
    let n = Vec3::new(1e-3, 0.0, 1.0);
    let tilted = Frame::new(p3(0.0, 0.0, 0.0), n, Vec3::Y).unwrap();
    let e = coplanar(&f, &tilted, 10.0, res()).unwrap_err();
    let GussetError::NotCoplanar { deviation } = e else {
        panic!()
    };
    assert!((deviation - 1e-2).abs() < 1e-6, "{deviation}");
    // Turned over is still the same plane.
    coplanar(
        &f,
        &Frame::new(p3(1.0, 1.0, 0.0), -Vec3::Z, Vec3::X).unwrap(),
        10.0,
        res(),
    )
    .unwrap();

    let s = Support::new(
        Frame::new(p3(1.0, 2.0, 3.0), Vec3::new(0.0, 0.0, 1.0), Vec3::X).unwrap(),
        vec![rect(0.0, 0.0, 1.0, 1.0)],
    )
    .unwrap();
    assert_eq!(s.pick(p3(9.0, -4.0, 10.0)), p3(9.0, -4.0, 3.0));
}

#[test]
fn a_gusset_is_the_same_wherever_the_corner_stands() {
    // The corner moved by (7, -3, 11): the plate's volume and outline do not change.
    let shift = Vec3::new(7.0, -3.0, 11.0);
    let (a, b) = corner();
    let place = |s: &Support| {
        let f = s.frame();
        Support::new(
            Frame::new(f.origin() + shift, f.z().as_vec(), f.x().as_vec()).unwrap(),
            s.regions().to_vec(),
        )
        .unwrap()
    };
    let g = proved(
        &place(&a),
        &place(&b),
        dims(60.0, 40.0, 10.0),
        Placement::Centre,
    )
    .unwrap();
    close(g.profile().area(), 1200.0, "area");
    let o = g.frame().origin();
    assert!((o - p3(7.0, 47.0, 11.0)).length() < 1e-12, "{o:?}");
}
