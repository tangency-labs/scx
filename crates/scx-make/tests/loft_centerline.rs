// Written for solidcorex. Apache-2.0.
//! The loft that follows a centerline (`scx_make::loft::loft_centerline`) against closed
//! forms: where a path of lines and arcs meets a plane, the Pappus volume of squares carried
//! square to a quarter circle, the frustum along a straight centerline, the straightened
//! planes, the open sheet without caps, and the refusals.
//!
//! Ported from the pin's solidcore `tests/loft_centerline.rs` and solidcore-ops
//! `tests/centerline.rs` (#24503); each number is the closed form's, not the pin's.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::loft::{
    CenterlinePlane, LoftError, LoftRefusal, Section, loft_centerline, loft_centerline_sheet,
    rail_through_middles,
};
use scx_make::{FrameError, MakeError, Path, Piece, Refusal};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::Segment;
use scx_testkit::bodies::check::{Tolerance, violations};

const R: f64 = 10.0;

fn res() -> Resolution {
    Document::default().resolution()
}

fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    Vec3::new(x, y, z).normalized().unwrap()
}

fn path(pieces: &[Piece]) -> Path {
    Path::new(pieces, res()).unwrap()
}

/// [`scx_make::loft::centerline_crossings`] of a path, under no budget.
fn centerline_crossings(
    centerline: &Path,
    planes: &[(Point3, UnitVec3)],
    res: Resolution,
) -> Result<Vec<f64>, MakeError> {
    let mut budget = Budget::unlimited();
    scx_make::loft::centerline_crossings(&centerline.into(), planes, res, &mut budget, &Stop::new())
}

/// The arc of radius [`R`] about the z axis from `(R, 0, 0)`, `angle` radians.
fn arc(angle: f64) -> Path {
    path(&[Piece::Arc {
        centre: Point3::ORIGIN,
        axis: unit(0.0, 0.0, 1.0),
        start: Point3::new(R, 0.0, 0.0),
        angle,
    }])
}

fn line(a: Point3, b: Point3) -> Piece {
    Piece::Line { from: a, to: b }
}

/// The square of half side `h` about the frame's origin.
fn square(frame: Frame, h: f64) -> Section {
    let p = [
        Point2::new(-h, -h),
        Point2::new(h, -h),
        Point2::new(h, h),
        Point2::new(-h, h),
    ];
    Section::new(
        frame,
        (0..4)
            .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
            .collect(),
    )
}

/// The square of half side `h` about the quarter circle's start, in the plane y = 0 square
/// to it.
fn first(h: f64) -> Section {
    let f = Frame::new(
        Point3::new(R, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    square(f.unwrap(), h)
}

/// The square of half side `h` about the quarter circle's end, in the plane x = 0 square to
/// it: [`first`] turned a quarter turn about z.
fn last(h: f64) -> Section {
    let f = Frame::new(
        Point3::new(0.0, R, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    square(f.unwrap(), h)
}

fn volume(b: &Brep) -> f64 {
    measure(b).volume
}

fn area(b: &Brep) -> f64 {
    measure(b).area
}

fn measure(b: &Brep) -> scx_mass::Mass {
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

fn lofted(
    sections: &[Section],
    centerline: &Path,
) -> Result<scx_make::Made<scx_make::loft::LoftFaces>, MakeError> {
    loft_centerline(
        sections,
        centerline,
        &mut PlainCx::new().cx(&Document::default()),
    )
}

fn refusal(e: MakeError) -> LoftRefusal {
    match e {
        MakeError::Loft(LoftError::Refused(r)) => r,
        other => panic!("not a loft refusal: {other:?}"),
    }
}

/// A line from the origin 10 along z meets the plane z = 4 at 0.4 of its length; the plane
/// z = 10 at its end, once; the plane z = 0 at its start; the plane z = 12 nowhere. Two lines
/// meeting on a plane meet it once.
#[test]
fn a_line_meets_a_plane_where_its_distance_is_zero() {
    let up = path(&[line(Point3::ORIGIN, Point3::new(0.0, 0.0, 10.0))]);
    let at = |z: f64| {
        up.plane_crossings(Point3::new(0.0, 0.0, z), Vec3::new(0.0, 0.0, 1.0), res())
            .unwrap()
    };
    let middle = at(4.0);
    assert_eq!(middle.len(), 1);
    assert!((middle[0] - 0.4).abs() <= 1e-15, "{middle:?}");
    assert_eq!(at(10.0), vec![1.0]);
    assert_eq!(at(0.0), vec![0.0]);
    assert!(at(12.0).is_empty());
    let bent = path(&[
        line(Point3::ORIGIN, Point3::new(0.0, 0.0, 5.0)),
        line(Point3::new(0.0, 0.0, 5.0), Point3::new(0.0, 0.0, 10.0)),
    ]);
    let z5 = bent.plane_crossings(Point3::new(0.0, 0.0, 5.0), Vec3::new(0.0, 0.0, 1.0), res());
    assert_eq!(z5.unwrap(), vec![0.5]);
}

/// The half circle of radius 10 about z from (10, 0, 0) meets the plane x = 5 at 60 degrees
/// (a third of it), the plane y = 5 at 30 and 150 degrees, and only touches the plane y = 10,
/// at its middle. Three quarters of the circle touch the plane x = -10 two thirds of the way
/// along: one crossing, not the same root twice.
#[test]
fn an_arc_meets_a_plane_at_the_roots_of_its_distance() {
    let half = arc(PI);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let y = Vec3::new(0.0, 1.0, 0.0);
    let x5 = half
        .plane_crossings(Point3::new(5.0, 0.0, 0.0), x, res())
        .unwrap();
    assert_eq!(x5.len(), 1);
    assert!((x5[0] - 1.0 / 3.0).abs() <= 1e-12, "{x5:?}");
    let y5 = half
        .plane_crossings(Point3::new(0.0, 5.0, 0.0), y, res())
        .unwrap();
    assert_eq!(y5.len(), 2);
    assert!((y5[0] - 1.0 / 6.0).abs() <= 1e-12, "{y5:?}");
    assert!((y5[1] - 5.0 / 6.0).abs() <= 1e-12, "{y5:?}");
    let touch = half
        .plane_crossings(Point3::new(0.0, R, 0.0), y, res())
        .unwrap();
    assert_eq!(touch.len(), 1);
    assert!((touch[0] - 0.5).abs() <= 1e-7, "{touch:?}");
    let far = arc(1.5 * PI)
        .plane_crossings(Point3::new(-R, 0.0, 0.0), x, res())
        .unwrap();
    assert_eq!(far.len(), 1, "{far:?}");
    assert!((far[0] - 2.0 / 3.0).abs() <= 1e-7, "{far:?}");
}

/// A piece lying in the plane and a plane with no normal are refused by name.
#[test]
fn a_piece_in_the_plane_is_refused() {
    let up = path(&[line(Point3::ORIGIN, Point3::new(0.0, 0.0, 10.0))]);
    let along = up.plane_crossings(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0), res());
    assert_eq!(along, Err(FrameError::InPlane { index: 0 }));
    let flat = arc(PI).plane_crossings(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), res());
    assert_eq!(flat, Err(FrameError::InPlane { index: 0 }));
    let none = up.plane_crossings(Point3::ORIGIN, Vec3::new(0.0, 0.0, 0.0), res());
    assert_eq!(none, Err(FrameError::Normal));
}

/// Squares of side 2 and 4 at the ends of the quarter circle, each square to it. In the
/// centerline's frame both are squares about it, so every station is a square about the
/// circle, square to it, its side growing evenly, and by Pappus the volume is
/// `R (pi / 2) (2^2 + 2 * 4 + 4^2) / 3`. The cubic skin is through stations one degree apart
/// (`h = pi / 180`); a skin straight between them would lose the inscribed polygon's share
/// `h^2 / 6` of the volume, and the cubic is asked within that. Given from the far end, the
/// sections build the same solid.
#[test]
fn squares_lofted_along_a_quarter_circle_have_the_pappus_volume() {
    let want = R * FRAC_PI_2 * 28.0 / 3.0;
    let h = PI / 180.0;
    for sections in [[first(1.0), last(2.0)], [last(2.0), first(1.0)]] {
        let made = lofted(&sections, &arc(FRAC_PI_2)).unwrap();
        assert!(
            made.faces.certificate.wires >= 18,
            "{}",
            made.faces.certificate.wires
        );
        let bad = violations(&made.body.edit(), Tolerance::default());
        assert!(bad.is_empty(), "{bad:?}");
        let v = volume(&made.body);
        assert!(
            (v - want).abs() <= h * h / 6.0 * want,
            "volume {v} against {want}"
        );
    }
    let crossings = centerline_crossings(
        &arc(FRAC_PI_2),
        &[
            (Point3::new(R, 0.0, 0.0), unit(0.0, 1.0, 0.0)),
            (Point3::new(0.0, R, 0.0), unit(-1.0, 0.0, 0.0)),
        ],
        res(),
    )
    .unwrap();
    assert_eq!(crossings, vec![0.0, 1.0]);
}

/// Along a straight centerline the frame never turns, so the loft is the plain loft: squares
/// of side 2 and 4, 10 apart, give the frustum `h / 3 (A_0 + A_1 + sqrt(A_0 A_1))`. The
/// centerline need not pass through the sections' middles, only through their planes, and
/// may run on past both.
#[test]
fn a_straight_centerline_gives_the_plain_loft() {
    let level = |z: f64| {
        Frame::new(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let sections = [square(level(0.0), 1.0), square(level(10.0), 2.0)];
    let centerline = path(&[line(
        Point3::new(7.0, 3.0, -5.0),
        Point3::new(7.0, 3.0, 20.0),
    )]);
    let planes: Vec<(Point3, UnitVec3)> = sections
        .iter()
        .map(|s| (s.frame.origin(), s.frame.z()))
        .collect();
    let u = centerline_crossings(&centerline, &planes, res()).unwrap();
    assert!(
        (u[0] - 0.2).abs() <= 1e-12 && (u[1] - 0.6).abs() <= 1e-12,
        "{u:?}"
    );
    let made = lofted(&sections, &centerline).unwrap();
    let want = 10.0 / 3.0 * 28.0;
    let v = volume(&made.body);
    assert!((v - want).abs() <= 1e-9 * want, "{v}");
}

/// Pulled straight, the quarter circle's end plane lies its arc length `pi R / 2` along the
/// start tangent +y from the start `(R, 0, 0)`, turned back a quarter turn about z: its axes
/// +y and +z become +x and +z. The start plane stays where it is.
#[test]
fn straightened_planes_lie_along_the_start_tangent() {
    let x = Vec3::new(1.0, 0.0, 0.0);
    let y = Vec3::new(0.0, 1.0, 0.0);
    let planes = [
        CenterlinePlane {
            frame: Frame::from_axes(Point3::new(R, 0.0, 0.0), x, -y).unwrap(),
            middle: Point3::new(R, 0.0, 0.0),
        },
        CenterlinePlane {
            frame: Frame::from_axes(Point3::new(0.0, R + 1.0, 0.0), y, x).unwrap(),
            middle: Point3::new(0.0, R, 0.0),
        },
    ];
    let moved = scx_make::loft::straightened(
        &(&arc(FRAC_PI_2)).into(),
        &planes,
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let near = |a: Vec3, b: Vec3| (a - b).length() <= 1e-12 * (1.0 + b.length());
    let o = |p: Point3| p - Point3::ORIGIN;
    assert!(
        near(o(moved[0].frame.origin()), Vec3::new(R, 0.0, 0.0)),
        "{:?}",
        moved[0]
    );
    assert!(near(*moved[0].frame.x(), x) && near(*moved[0].frame.z(), -y));
    assert!(
        near(
            o(moved[1].frame.origin()),
            Vec3::new(R + 1.0, FRAC_PI_2 * R, 0.0)
        ),
        "{:?}",
        moved[1]
    );
    assert!(
        near(*moved[1].frame.x(), x) && near(*moved[1].frame.z(), -y),
        "{:?}",
        moved[1]
    );
    assert!(near(o(moved[1].middle), Vec3::new(R, FRAC_PI_2 * R, 0.0)));
}

/// The two ends of a half circle lie in one plane, y = 0: a section there is at the end
/// nearest its middle. A middle on the axis is as near one end as the other, and refused.
#[test]
fn a_plane_met_twice_is_met_nearest_the_section() {
    let about = |x: f64| (Point3::new(x, 0.0, 1.0), unit(0.0, 1.0, 0.0));
    let u = centerline_crossings(&arc(PI), &[about(R - 2.0), about(3.0 - R)], res()).unwrap();
    assert_eq!(u, vec![0.0, 1.0]);
    let e = centerline_crossings(&arc(PI), &[about(R), about(0.0)], res()).unwrap_err();
    assert_eq!(refusal(e), LoftRefusal::CenterlineTie { section: 1 });
}

/// Refused, naming why: a centerline that stops short of a section's plane, one with a
/// corner, and crossings out of the sections' order. The sections may be given from the
/// centerline's far end.
#[test]
fn a_centerline_that_cannot_carry_the_sections_is_refused() {
    let up = |a: f64, b: f64| line(Point3::new(0.0, 0.0, a), Point3::new(0.0, 0.0, b));
    let plane = |z: f64| (Point3::new(0.0, 0.0, z), unit(0.0, 0.0, 1.0));
    let e = centerline_crossings(&path(&[up(0.0, 5.0)]), &[plane(0.0), plane(10.0)], res());
    assert_eq!(
        refusal(e.unwrap_err()),
        LoftRefusal::CenterlineMissesPlane { section: 1 }
    );
    let cornered = path(&[
        up(0.0, 5.0),
        line(Point3::new(0.0, 0.0, 5.0), Point3::new(5.0, 0.0, 5.0)),
    ]);
    let e = centerline_crossings(&cornered, &[plane(0.0), plane(4.0)], res()).unwrap_err();
    assert!(matches!(refusal(e), LoftRefusal::CenterlineCorner { fraction } if fraction == 0.5),);
    let long = path(&[up(0.0, 10.0)]);
    let e = centerline_crossings(&long, &[plane(0.0), plane(8.0), plane(4.0)], res());
    assert_eq!(refusal(e.unwrap_err()), LoftRefusal::CenterlineOrder);
    let back = centerline_crossings(&long, &[plane(10.0), plane(4.0), plane(0.0)], res()).unwrap();
    assert!(
        back[0] == 1.0 && (back[1] - 0.4).abs() <= 1e-15 && back[2] == 0.0,
        "{back:?}"
    );
    // the loft names the same refusals: a quarter circle cut short misses the last plane
    let e = lofted(&[first(1.0), last(2.0)], &arc(1.0)).unwrap_err();
    assert_eq!(
        refusal(e),
        LoftRefusal::CenterlineMissesPlane { section: 1 }
    );
    // a helix piece's crossings are not found
    let helix = path(&[Piece::Helix {
        centre: Point3::ORIGIN,
        axis: unit(0.0, 0.0, 1.0),
        start: Point3::new(R, 0.0, 0.0),
        angle: PI,
        rise: 1.0,
    }]);
    let e = centerline_crossings(&helix, &[plane(1.0)], res()).unwrap_err();
    assert!(
        matches!(
            e,
            MakeError::Refused(Refusal::Path(FrameError::HelixCrossing { index: 0 }))
        ),
        "{e:?}"
    );
}

/// Three equal squares along a half circle, at its ends and its middle: the two end sections
/// lie in one plane (a plain loft refuses them), and every station is the same square square
/// to the circle, so the solid is half a square torus, by Pappus `4 h^2 pi R` within the
/// polygon share `h^2 / 6` of a skin through stations one degree apart.
#[test]
fn a_u_bend_carries_its_sections_round() {
    let turned = |angle: f64| {
        let (s, c) = (fmath::sin(angle), fmath::cos(angle));
        Frame::new(
            Point3::new(R * c, R * s, 0.0),
            Vec3::new(-s, c, 0.0),
            Vec3::new(c, s, 0.0),
        )
        .unwrap()
    };
    let sections = [
        square(turned(0.0), 1.0),
        square(turned(FRAC_PI_2), 1.0),
        square(turned(PI), 1.0),
    ];
    let made = lofted(&sections, &arc(PI)).unwrap();
    let bad = violations(&made.body.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
    let want = 4.0 * PI * R;
    let h = PI / 180.0;
    let v = volume(&made.body);
    assert!(
        (v - want).abs() <= h * h / 6.0 * want,
        "volume {v} against {want}"
    );
}

/// Without caps the loft is the open sheet of its walls (the pin's `cap` false): along a
/// straight centerline the frustum's four trapezoids, squares of side 2 and 4 ten apart, of area
/// `4 (2 + 4) / 2 sqrt(10^2 + 1)`. Along the quarter circle the sheet is the solid's walls: the
/// solid's area less its two square caps, 4 and 16.
#[test]
fn without_caps_the_loft_is_the_sheet_of_its_walls() {
    let level = |z: f64| {
        Frame::new(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let sections = [square(level(0.0), 1.0), square(level(10.0), 2.0)];
    let centerline = path(&[line(
        Point3::new(0.0, 0.0, -5.0),
        Point3::new(0.0, 0.0, 20.0),
    )]);
    let cx = || PlainCx::new();
    let sheet =
        loft_centerline_sheet(&sections, &centerline, &mut cx().cx(&Document::default())).unwrap();
    assert_eq!((sheet.faces.start, sheet.faces.end), (None, None));
    assert_eq!(sheet.faces.walls.len(), 4);
    let bad = violations(&sheet.body.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
    let want = 12.0 * 101.0f64.sqrt();
    let a = area(&sheet.body);
    assert!((a - want).abs() <= 1e-9 * want, "area {a} against {want}");

    let sections = [first(1.0), last(2.0)];
    let solid = lofted(&sections, &arc(FRAC_PI_2)).unwrap();
    let sheet = loft_centerline_sheet(
        &sections,
        arc(FRAC_PI_2),
        &mut cx().cx(&Document::default()),
    )
    .unwrap();
    assert_eq!(sheet.faces.walls.len(), solid.faces.walls.len());
    assert_eq!(sheet.faces.certificate, solid.faces.certificate);
    let bad = violations(&sheet.body.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
    let (a, want) = (area(&sheet.body), area(&solid.body) - 20.0);
    assert!((a - want).abs() <= 1e-9 * want, "area {a} against {want}");
}

/// The station at the middle of the quarter circle (`u = 1/2`, 45 degrees) is the square of
/// half side `1.5` square to the circle there, so its four corners, `R (cos, sin, 0)` plus or
/// minus `1.5` along the radius and along z, lie on the skin. The skin is a cubic through
/// stations one degree apart (`h = pi / 180`): a skin straight between them would be within
/// the chord's sagitta `rho h^2 / 8` of a circle of radius `rho`, the corners' circles having
/// radius at most `R + 1.5 <= R + 2`, so the corners are asked within `(R + 2) h^2 / 8` of
/// the walls (the pin's `stations_along_a_quarter_circle_stay_square_to_it`).
#[test]
fn the_middle_stations_corners_lie_on_the_skin() {
    let made = lofted(&[first(1.0), last(2.0)], &arc(FRAC_PI_2)).unwrap();
    let (s, c) = (fmath::sin(PI / 4.0), fmath::cos(PI / 4.0));
    let radial = Vec3::new(c, s, 0.0);
    let middle = Point3::new(R * c, R * s, 0.0);
    let h = PI / 180.0;
    let bound = (R + 2.0) * h * h / 8.0;
    let from_walls = |p: Point3| {
        scx_bodyq::closest_to_point(
            &made.body,
            &made.faces.walls,
            &[],
            p,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .unwrap()
        .distance
        .mm()
    };
    let mut worst = 0.0f64;
    for (a, b) in [(1.5, 1.5), (1.5, -1.5), (-1.5, 1.5), (-1.5, -1.5)] {
        let corner = middle + radial * a + Vec3::new(0.0, 0.0, b);
        worst = worst.max(from_walls(corner));
        // the measure sees an offset: a corner pushed 0.01 out along z is that far (the
        // skin's wall there is the plane-like top, so the distance is 0.01 within the bound)
        let out = corner + Vec3::new(0.0, 0.0, 0.01 * b.signum());
        assert!(from_walls(out) > 2.0 * bound, "{}", from_walls(out));
    }
    assert!(
        worst <= bound,
        "corner {worst} from the walls, bound {bound}"
    );
}

// The pin's `loft_centerline::a_rail_through_the_circles_middles_is_told_from_guide_rails`
// (#28061, T-5169): the quarter circle of radius 20 from the middle of a circle of radius 5 on
// XY at the origin to the middle of one square to x at (20, 0, 20) crosses both planes at their
// circles' centres, 5 from each outline: it runs through the middles, either way along it and
// with the sections either way round. A rail that crosses a plane on its circle (a guide rail),
// or outside it, does not; nor does a rail past one section only, or past a loop with a
// free-form piece.
#[test]
fn a_rail_through_the_circles_middles_is_told_from_guide_rails() {
    let circle = vec![Segment::circle(
        Point2::new(0.0, 0.0),
        5.0,
        scx_num::frame::Sense::Forward,
    )];
    let a = Section::new(
        Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        circle.clone(),
    );
    let b = Section::new(
        Frame::new(Point3::new(20.0, 0.0, 20.0), Vec3::X, Vec3::Y).unwrap(),
        circle,
    );
    let quarter: Vec<Point3> = (0..=64)
        .map(|i| {
            let t = FRAC_PI_2 * f64::from(i) / 64.0;
            let (s, c) = fmath::sin_cos(t);
            Point3::new(20.0 - 20.0 * c, 0.0, 20.0 * s)
        })
        .collect();
    let back: Vec<Point3> = quarter.iter().rev().copied().collect();
    let (ab, ba) = ([a.clone(), b.clone()], [b.clone(), a.clone()]);
    assert!(rail_through_middles(&ab, &quarter));
    assert!(rail_through_middles(&ab, &back));
    assert!(rail_through_middles(&ba, &quarter));
    let shifted = |dx: f64| -> Vec<Point3> {
        quarter
            .iter()
            .map(|p| Point3::new(p.x + dx, p.y, p.z))
            .collect()
    };
    // starts on circle a's outline, at (5, 0, 0): a guide rail
    assert!(!rail_through_middles(&ab, &shifted(5.0)));
    let guide = [Point3::new(5.0, 0.0, 0.0), Point3::new(20.0, 5.0, 20.0)];
    assert!(!rail_through_middles(&ab, &guide));
    let outside = [Point3::new(9.0, 0.0, 0.0), Point3::new(20.0, 9.0, 20.0)];
    assert!(!rail_through_middles(&ab, &outside));
    assert!(!rail_through_middles(&ab[..1], &quarter));
    // a loop with a free-form piece: left a guide rail, as the pin leaves it
    let (p, q) = (Point2::new(5.0, 0.0), Point2::new(-5.0, 0.0));
    let bulged = vec![
        Segment::cubic(p, Point2::new(5.0, 7.0), Point2::new(-5.0, 7.0), q),
        Segment::line(q, p),
    ];
    let c = Section::new(
        Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        bulged,
    );
    let up = [Point3::new(0.0, 1.0, -1.0), Point3::new(0.0, 1.0, 30.0)];
    let level = Section::new(
        Frame::new(Point3::new(0.0, 0.0, 20.0), Vec3::Z, Vec3::X).unwrap(),
        vec![Segment::circle(
            Point2::new(0.0, 1.0),
            4.0,
            scx_num::frame::Sense::Forward,
        )],
    );
    assert!(!rail_through_middles(&[c, level.clone()], &up));
    let d = Section::new(
        Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        vec![Segment::circle(
            Point2::new(0.0, 1.0),
            4.0,
            scx_num::frame::Sense::Forward,
        )],
    );
    assert!(rail_through_middles(&[d, level], &up));
}
