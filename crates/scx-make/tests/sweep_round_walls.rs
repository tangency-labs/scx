// Written for solidcorex. Apache-2.0.
//! A whole circle centred on a straight path's line keeps its wall exactly under a twist and
//! an end scale (KC-4, SolidCraft's `straight_axis` / `circle_on_axis`): the twist turns it
//! onto itself, so its wall is a cylinder, or a cone under an end scale; the rest of the
//! profile goes on the procedural walls as before.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{Made, Orientation, Path, PathFrame, Piece, Shape, SweepFaces, Wall, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn doc() -> Document {
    Document::default()
}

const LENGTH: f64 = 40.0;

/// The straight path `LENGTH` up `+z` from the origin.
fn up() -> Path {
    let pieces = [Piece::Line {
        from: Point3::ORIGIN,
        to: Point3::new(0.0, 0.0, LENGTH),
    }];
    Path::new(&pieces, doc().resolution()).unwrap()
}

fn swept(profile: &Region, twist: f64, end_scale: f64) -> Made<SweepFaces> {
    let frame = PathFrame::Shaped(Shape {
        orientation: Orientation::Perpendicular,
        twist,
        end_scale,
    });
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    sweep(profile, &at, &up(), &frame, &mut PlainCx::new().cx(&doc())).unwrap()
}

fn circle(x: f64, r: f64) -> Segment {
    Segment::circle(Point2::new(x, 0.0), r, Sense::Forward)
}

fn square(a: f64) -> Vec<Segment> {
    let p = [[-a, -a], [a, -a], [a, a], [-a, a]];
    (0..4)
        .map(|i| {
            let (s, e) = (p[i], p[(i + 1) % 4]);
            Segment::line(Point2::new(s[0], s[1]), Point2::new(e[0], e[1]))
        })
        .collect()
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

fn volume(b: &Brep, accuracy: f64) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(accuracy).unwrap()).with_about(Point3::ORIGIN);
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

/// `scx_check` at import scope: a clean solid.
fn checked(b: &Brep) {
    let d = doc();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&d);
    let report = scx_check::check(b, cx, scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, scx_check::Class::Solid);
}

/// The surface kind of loop `l`'s segment `i` wall.
fn kind(made: &Made<SweepFaces>, l: usize, i: usize) -> &'static str {
    let Wall::Face(f) = made.faces.walls[0][l][i] else {
        panic!("{:?}", made.faces.walls[0][l][i]);
    };
    match made.body.face(f).unwrap().surface() {
        Surface::Cylinder(_) => "cylinder",
        Surface::Cone(_) => "cone",
        Surface::Procedural(_) => "procedural",
        Surface::Plane(_) => "plane",
        _ => "other",
    }
}

/// SolidCraft's case: a square with a round hole on the path's line, twisted a quarter turn.
/// The hole's wall is the exact cylinder; the square's walls are procedural. Each section is
/// the profile turned, so the volume is its area times the length.
#[test]
fn a_twisted_square_keeps_its_bore_a_cylinder() {
    let made = swept(
        &region(square(5.0), vec![vec![circle(0.0, 2.0)]]),
        FRAC_PI_2,
        1.0,
    );
    assert_eq!(kind(&made, 1, 0), "cylinder");
    assert_eq!(kind(&made, 0, 0), "procedural");
    let want = (100.0 - PI * 4.0) * LENGTH;
    let got = volume(&made.body, 1e-9);
    assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
    checked(&made.body);
}

/// A ring twisted and doubled in size: both walls are cones, the volume the two frustums'
/// difference, `pi L / 3 (R0^2 + R0 R1 + R1^2)` each.
#[test]
fn a_twisted_scaled_ring_is_two_cones() {
    let made = swept(
        &region(vec![circle(0.0, 5.0)], vec![vec![circle(0.0, 2.0)]]),
        1.0,
        2.0,
    );
    assert_eq!(kind(&made, 0, 0), "cone");
    assert_eq!(kind(&made, 1, 0), "cone");
    let frustum = |r0: f64, r1: f64| PI * LENGTH / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1);
    let want = frustum(5.0, 10.0) - frustum(2.0, 4.0);
    let got = volume(&made.body, 1e-12);
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
    checked(&made.body);
}

/// A hole off the path's line turns about it: its wall stays procedural.
#[test]
fn a_bore_off_the_line_is_swept_as_before() {
    let made = swept(
        &region(square(5.0), vec![vec![circle(2.0, 1.0)]]),
        FRAC_PI_2,
        1.0,
    );
    assert_eq!(kind(&made, 1, 0), "procedural");
    let want = (100.0 - PI) * LENGTH;
    let got = volume(&made.body, 1e-9);
    assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
}

/// The point at `deg` degrees on the circle of radius `r` about the origin.
fn polar(r: f64, deg: f64) -> Point2 {
    let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
    Point2::new(r * c, r * s)
}

/// An annulus sector from 10 to 130 degrees between radii 2 and 5 about `o`: two arcs of a
/// third of a turn (not whole quarter arcs) and two radial lines.
fn sector_about(o: Point2) -> Region {
    let at = |r: f64, deg: f64| {
        let p = polar(r, deg);
        Point2::new(o.x + p.x, o.y + p.y)
    };
    let (a, b, c, d) = (at(2.0, 10.0), at(5.0, 10.0), at(5.0, 130.0), at(2.0, 130.0));
    region(
        vec![
            Segment::line(a, b),
            Segment::arc(o, b, c, Sense::Forward),
            Segment::line(c, d),
            Segment::arc(o, d, a, Sense::Reversed),
        ],
        Vec::new(),
    )
}

/// The sector's area.
fn sector_area() -> f64 {
    (120.0_f64.to_radians() / 2.0) * (25.0 - 4.0)
}

/// The volume of a profile of area `area` swept `LENGTH` under an end scale `k` (any twist):
/// each section is the profile turned and scaled by `1 + (k - 1) a / L`, so the volume is
/// `area L (1 + k + k^2) / 3`.
fn swept_volume(area: f64, k: f64) -> f64 {
    area * LENGTH * (1.0 + k + k * k) / 3.0
}

/// The surface kind of each of loop 0's walls.
fn kinds(made: &Made<SweepFaces>) -> Vec<&'static str> {
    (0..made.faces.walls[0][0].len())
        .map(|i| kind(made, 0, i))
        .collect()
}

/// PF1758: an arc of any extent keeps its closed form on the procedural walls: each arc's
/// wall holds the conic (not a rational NURBS generator). The sector stands off the path's
/// line, twisted and scaled to half (a sweep along the path, not a screw, PF1756), so its
/// arcs turn about the line and stay procedural; it holds `A L (1 + k + k^2) / 3`.
#[test]
fn twisted_part_arcs_keep_their_conic() {
    let made = swept(&sector_about(Point2::new(1.0, 0.5)), 0.5, 0.5);
    for i in [1, 3] {
        let Wall::Face(f) = made.faces.walls[0][0][i] else {
            panic!("wall {i}");
        };
        let Surface::Procedural(p) = made.body.face(f).unwrap().surface() else {
            panic!("wall {i} is not procedural");
        };
        let scx_surface::Definition::Sweep(s) = p.definition() else {
            panic!("wall {i} is not a sweep");
        };
        assert!(
            matches!(s.generator(), scx_surface::Generator::Conic { .. }),
            "wall {i}: {:?}",
            s.generator()
        );
    }
    let want = swept_volume(sector_area(), 0.5);
    let got = volume(&made.body, 1e-9);
    assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
    checked(&made.body);
}

/// PF1758(a): arcs centred on the path's line turn onto their own circles, so under a twist
/// their walls are bands of exact cylinders between helices (both ways round), and the
/// lines' walls stay procedural. Every section is the sector turned: its area times the
/// length.
#[test]
fn twisted_sector_on_the_line_has_cylinder_arcs() {
    for twist in [0.5, -0.5, 2.0] {
        let made = swept(&sector_about(Point2::new(0.0, 0.0)), twist, 1.0);
        assert_eq!(
            kinds(&made),
            ["procedural", "cylinder", "procedural", "cylinder"],
            "twist {twist}"
        );
        let want = swept_volume(sector_area(), 1.0);
        let got = volume(&made.body, 1e-9);
        assert!(
            (got - want).abs() <= 1e-6 * want,
            "twist {twist}: {got} vs {want}"
        );
        checked(&made.body);
    }
}

/// PF1758(a): under an end scale the arcs' walls are cones, twisted or not, and the lines' walls are
/// planes where there is no twist (issue 4503); the volume is the scaled sections' integral.
#[test]
fn scaled_sector_on_the_line_has_cone_arcs() {
    for (twist, k, side) in [(0.7, 1.5, "procedural"), (0.0, 0.6, "plane")] {
        let made = swept(&sector_about(Point2::new(0.0, 0.0)), twist, k);
        assert_eq!(
            kinds(&made),
            [side, "cone", side, "cone"],
            "twist {twist} scale {k}"
        );
        let want = swept_volume(sector_area(), k);
        let got = volume(&made.body, 1e-9);
        assert!(
            (got - want).abs() <= 1e-6 * want,
            "twist {twist} scale {k}: {got} vs {want}"
        );
        checked(&made.body);
    }
}

/// PF1758(a): on a sweep along the path (scaled a little, so not a screw: PF1756), an arc
/// whose band would wrap past a whole turn about the line over the length (its angle and the
/// twist together a turn or more) stays procedural. Two arcs of one circle on the line are one
/// arc (PF7381), so one cone, which each of them names. Unscaled, the same
/// sector is a screw about the line, whose arcs sweep exact cylinders at any twist.
#[test]
fn bands_are_decided_up_front() {
    // each arc 120 degrees, the twist 250 degrees: past a turn
    let made = swept(
        &sector_about(Point2::new(0.0, 0.0)),
        250.0_f64.to_radians(),
        0.9,
    );
    assert_eq!(
        kinds(&made),
        ["procedural", "procedural", "procedural", "procedural"]
    );
    checked(&made.body);
    let made = swept(
        &sector_about(Point2::new(0.0, 0.0)),
        250.0_f64.to_radians(),
        1.0,
    );
    assert_eq!(
        kinds(&made),
        ["procedural", "cylinder", "procedural", "cylinder"]
    );
    let want = swept_volume(sector_area(), 1.0);
    let got = volume(&made.body, 1e-9);
    assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
    checked(&made.body);
    // a half disc whose round side is two quarter arcs on the line
    let o = Point2::new(0.0, 0.0);
    let (a, b, c) = (polar(3.0, 0.0), polar(3.0, 90.0), polar(3.0, 180.0));
    let made = swept(
        &region(
            vec![
                Segment::arc(o, a, b, Sense::Forward),
                Segment::arc(o, b, c, Sense::Forward),
                Segment::line(c, a),
            ],
            Vec::new(),
        ),
        0.5,
        0.9,
    );
    assert_eq!(kinds(&made), ["cone", "cone", "procedural"]);
    assert_eq!(made.body.faces().count(), 4, "two walls and two caps");
    let want = swept_volume(PI * 9.0 / 2.0, 0.9);
    let got = volume(&made.body, 1e-9);
    assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
    checked(&made.body);
}

/// The notched r 30 circle of PF1739: notch k on the ray at 90 + 30 k degrees, its flanks the
/// lines `y = 25 +- x` (turned), its root the r 2 arc about `(0, 25 + 2 sqrt 2)` tangent to
/// both; between notches arcs of the r 30 circle about the origin.
fn notched() -> Region {
    use core::f64::consts::SQRT_2;
    let turn = |p: Point2, k: usize| {
        #[allow(clippy::cast_precision_loss)]
        let (s, c) = scx_num::fmath::sin_cos((30.0 * k as f64).to_radians());
        Point2::new(c * p.x - s * p.y, s * p.x + c * p.y)
    };
    let x_out = 0.5 * (-25.0 + (625.0_f64 + 550.0).sqrt());
    let out_r = Point2::new(x_out, 25.0 + x_out);
    let out_l = Point2::new(-x_out, 25.0 + x_out);
    let in_r = Point2::new(SQRT_2, 25.0 + SQRT_2);
    let in_l = Point2::new(-SQRT_2, 25.0 + SQRT_2);
    let root = Point2::new(0.0, 25.0 + 2.0 * SQRT_2);
    let o = Point2::new(0.0, 0.0);
    let mut segs = Vec::new();
    for k in 0..12 {
        segs.push(Segment::line(turn(out_r, k), turn(in_r, k)));
        segs.push(Segment::arc(
            turn(root, k),
            turn(in_r, k),
            turn(in_l, k),
            Sense::Reversed,
        ));
        segs.push(Segment::line(turn(in_l, k), turn(out_l, k)));
        segs.push(Segment::arc(
            o,
            turn(out_l, k),
            turn(out_r, (k + 1) % 12),
            Sense::Forward,
        ));
    }
    region(segs, Vec::new())
}

/// PF1739's sweep (15 mm up z, twisted 30 degrees): the twelve r 30 arcs are cylinders, the
/// flanks and the roots procedural; the volume is the one the all-procedural sweep had
/// (38289.859792401, the profile's area times the length).
#[test]
fn the_notched_twisted_sweep_has_cylinder_arcs() {
    let path = Path::new(
        &[Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 0.0, 15.0),
        }],
        doc().resolution(),
    )
    .unwrap();
    let frame = PathFrame::Shaped(Shape {
        orientation: Orientation::Perpendicular,
        twist: 30.0_f64.to_radians(),
        end_scale: 1.0,
    });
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let made = sweep(
        &notched(),
        &at,
        &path,
        &frame,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    for (i, k) in kinds(&made).iter().enumerate() {
        let want = if i % 4 == 3 { "cylinder" } else { "procedural" };
        assert_eq!(*k, want, "wall {i}");
    }
    let got = volume(&made.body, 1e-12);
    let want = 38_289.859_792_401;
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
    checked(&made.body);
}

/// The point at `deg` degrees on the circle of radius 8 about the origin.
fn on8(deg: f64) -> Point2 {
    polar(8.0, deg)
}

/// The pin's D (#27489): an arc of radius 8 about the path's line from -60 to 240 degrees
/// and its chord.
fn d_outer() -> Vec<Segment> {
    vec![
        Segment::arc(Point2::ORIGIN, on8(-60.0), on8(240.0), Sense::Forward),
        Segment::line(on8(240.0), on8(-60.0)),
    ]
}

/// The D's area: the sector of 300 degrees and the triangle under its chord.
fn d_area() -> f64 {
    let (a0, a1) = ((-60f64).to_radians(), 240f64.to_radians());
    32.0 * (a1 - a0) + 32.0 * scx_num::fmath::sin(core::f64::consts::TAU - (a1 - a0))
}

/// PF2091 (pin #27489, `a_twisted_arc_about_the_axis_sweeps_its_cylinder`): a D twisted
/// about the path's line keeps its arc's wall the exact cylinder, out on a solid and in on a
/// hole, the volume the section's area times the length. The pin keeps a B-spline wall past a
/// whole turn of arc and twist (370 degrees) and under growth; here the arc's wall is
/// decided up front from the law (PF1758), so it is the cylinder past a turn too and a cone
/// when it grows, each with the exact volume.
#[test]
fn a_twisted_d_keeps_its_arc_on_its_cylinder() {
    let area = d_area();
    for twist in [PI / 4.0, -PI / 4.0, 70f64.to_radians()] {
        let made = swept(&region(d_outer(), vec![]), twist, 1.0);
        assert_eq!(kind(&made, 0, 0), "cylinder", "twist {twist}");
        let want = area * LENGTH;
        let got = volume(&made.body, 1e-9);
        assert!(
            (got - want).abs() <= 1e-6 * want,
            "twist {twist}: {got} vs {want}"
        );
        checked(&made.body);
    }
    // the D as a hole in a 40 square, running the other way
    let hole = vec![
        Segment::line(on8(-60.0), on8(240.0)),
        Segment::arc(Point2::ORIGIN, on8(240.0), on8(-60.0), Sense::Reversed),
    ];
    let made = swept(&region(square(20.0), vec![hole]), PI / 4.0, 1.0);
    assert_eq!(kind(&made, 1, 1), "cylinder");
    let want = (1600.0 - area) * LENGTH;
    let got = volume(&made.body, 1e-9);
    assert!((got - want).abs() <= 1e-6 * want, "hole: {got} vs {want}");
    checked(&made.body);
    // grown to 1.2 times: a cone, `A L (1 + k + k^2) / 3`
    let made = swept(&region(d_outer(), vec![]), PI / 4.0, 1.2);
    assert_eq!(kind(&made, 0, 0), "cone");
    let want = swept_volume(area, 1.2);
    let got = volume(&made.body, 1e-9);
    assert!((got - want).abs() <= 1e-6 * want, "grown: {got} vs {want}");
    checked(&made.body);
}
