// Written for solidcorex. Apache-2.0.
//! SolidCraft's `crates/kernel-solidcore/src/smlib_sweeps_tests.rs` (3ca17ff6e4): extrusions,
//! revolutions, screws, sweeps and lofts through SMLib, restated on scx-make. SolidCraft
//! measured volumes on a mesh (within about 1e-3); scx measures them exactly, so the bounds
//! here are SolidCraft's or tighter.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_brep::op::PlainCx;
use scx_check::{Class, Finding, Scope, check};
use scx_make::loft::{Loft, LoftEnd, LoftRules, Section, loft, loft_to_point};
use scx_make::{
    Dimension, MakeError, PathFrame, Rail, RailFit, Rails, Refusal, Screw, ScrewAxis, Shape, Span,
    Turn, Wall, cylinder, extrude, extrude_joined, revolve, screw, sweep, torus,
};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;

use super::{
    arc, bounds, close, distinct, doc, line, p2, p3, path, plane, planes, polygon, region, solid,
    volume, xy, xz,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The face ids a revolve's or sweep's walls name (on-axis and buried segments name none).
fn wall_faces(walls: &[Wall]) -> Vec<scx_brep::FaceId> {
    walls
        .iter()
        .flat_map(|w| match *w {
            Wall::Face(f) => vec![f],
            Wall::Split { before, after } => vec![before, after],
            _ => vec![],
        })
        .collect()
}

fn plain() -> PathFrame {
    PathFrame::Shaped(Shape::PLAIN)
}

fn shaped(twist: f64, end_scale: f64) -> PathFrame {
    PathFrame::Shaped(Shape {
        twist,
        end_scale,
        ..Shape::PLAIN
    })
}

/// `an_extrusion_names_its_caps_and_walls_and_keeps_their_sources`: a 10 x 6 rectangle
/// extruded 5 is the prism 300, its two caps and a wall per segment, each its own plane face.
/// (SolidCraft's construction sources are its own record; the drafted disc of the same test is
/// scx-taper's `sc_b15_drafts.rs`.)
#[test]
fn an_extrusion_names_its_caps_and_walls_and_keeps_their_sources() {
    let r = region(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0, 6.0], [0.0, 6.0]]),
        vec![],
    );
    let m = extrude(
        &r,
        &xy(0.0),
        Span::new(mm(2.0), mm(7.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    close(volume(&m.body), 300.0, 1e-12, "prism");
    assert_eq!(m.body.faces().count(), 6);
    assert_eq!(m.faces.walls.len(), 1);
    let mut all = m.faces.walls[0].clone();
    assert_eq!(all.len(), 4);
    all.extend([m.faces.start, m.faces.end]);
    distinct(&all);
    assert_eq!(planes(&m.body), 6);
}

/// `a_screw_whose_turns_overlap_names_every_trimmed_wall_by_its_profile_segment`: a trapezoid
/// 0.6 wide at radius 8 and 1.7 wide at radius 6 screwed eight turns of pitch 1.6 about z: its
/// turns overlap in the bore. The body is one solid, Full-clean, and every face is a cap or a
/// wall of one of the four segments (no face without a segment).
#[test]
fn a_screw_whose_turns_overlap_names_every_trimmed_wall_by_its_profile_segment() {
    let section = region(
        polygon(&[[8.0, -0.3], [8.0, 0.3], [6.0, 0.85], [6.0, -0.85]]),
        vec![],
    );
    let m = screw(
        &section,
        &xz(),
        ScrewAxis::of(&xz()),
        &Screw {
            pitch: 1.6,
            turns: 8.0,
            law: vec![],
        },
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    let f = &m.faces;
    assert!(!f.start.is_empty() && !f.end.is_empty());
    let mut named: Vec<_> = f.start.iter().chain(&f.end).copied().collect();
    for (k, seg) in f.walls[0].iter().enumerate() {
        assert!(!seg.is_empty(), "segment {k} names no wall");
        named.extend(seg);
    }
    named.sort();
    named.dedup();
    let mut faces: Vec<_> = m.body.faces().map(scx_brep::Face::id).collect();
    faces.sort();
    assert_eq!(named, faces, "every face is a cap or a segment's wall");
}

/// `an_extrusion_of_one_curve_drawn_in_many_pieces_names_every_piece_on_its_wall`: an ellipse
/// (20 by 7) in 256 cubic pieces, tangent through each joint, extruded 3 as the one curve they
/// are: one wall, which every piece names, and the two caps. The volume is the cubics' own
/// area (Green's theorem on each cubic, exact) times 3.
#[test]
fn an_extrusion_of_one_curve_drawn_in_many_pieces_names_every_piece_on_its_wall() {
    let (n, a, b) = (256usize, 20.0, 7.0);
    let h = TAU / n as f64;
    let at = |i: usize| {
        let (s, c) = fmath::sin_cos((i % n) as f64 * h);
        ([a * c, b * s], [-a * s * h / 3.0, b * c * h / 3.0])
    };
    let mut area = 0.0;
    let segs: Vec<Segment> = (0..n)
        .map(|i| {
            let ((p0, d0), (p3_, d3)) = (at(i), at(i + 1));
            let q = [
                p0,
                [p0[0] + d0[0], p0[1] + d0[1]],
                [p3_[0] - d3[0], p3_[1] - d3[1]],
                p3_,
            ];
            area += cubic_area(q);
            Segment::cubic(
                p2(q[0][0], q[0][1]),
                p2(q[1][0], q[1][1]),
                p2(q[2][0], q[2][1]),
                p2(q[3][0], q[3][1]),
            )
        })
        .collect();
    let r = region(segs, vec![]);
    let joins = vec![(0..n).map(|i| i > 0).collect::<Vec<bool>>()];
    let m = extrude_joined(
        &r,
        &joins,
        &xy(0.0),
        Span::new(mm(0.0), mm(3.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    assert_eq!(m.body.faces().count(), 3, "one wall and the caps");
    let wall = m.faces.walls[0][0];
    assert!(m.faces.walls[0].iter().all(|w| *w == wall));
    close(
        volume(&m.body),
        3.0 * area,
        1e-9,
        "the drawn ellipse's prism",
    );
}

/// The signed area a cubic Bezier sweeps about the origin, `1/2 int (x y' - y x') dt`, exact
/// (the integrand is a polynomial of degree 4: five-point Gauss-Legendre is exact to 9).
pub fn cubic_area(q: [[f64; 2]; 4]) -> f64 {
    let gl = [
        (0.0, 128.0 / 225.0),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (0.906_179_845_938_664, 0.236_926_885_056_189_08),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_08),
    ];
    let mut s = 0.0;
    for (x, w) in gl {
        let t = 0.5 * (x + 1.0);
        let u = 1.0 - t;
        let b = [u * u * u, 3.0 * u * u * t, 3.0 * u * t * t, t * t * t];
        let d = [
            -3.0 * u * u,
            3.0 * u * u - 6.0 * u * t,
            6.0 * u * t - 3.0 * t * t,
            3.0 * t * t,
        ];
        let (mut p, mut dp) = ([0.0; 2], [0.0; 2]);
        for k in 0..4 {
            for c in 0..2 {
                p[c] += b[k] * q[k][c];
                dp[c] += d[k] * q[k][c];
            }
        }
        s += 0.5 * w * 0.5 * (p[0] * dp[1] - p[1] * dp[0]);
    }
    s
}

/// `a_revolution_names_its_walls_by_segment_and_skips_the_axis`: a half disc of radius 5 on
/// the y axis turned whole is the sphere, its one wall from the arc and none from the segment
/// on the axis; a 2 x 2 square 6 off the axis turned a quarter is Pappus's `pi/2 7 4`, its two
/// caps and a wall per segment.
#[test]
fn a_revolution_names_its_walls_by_segment_and_skips_the_axis() {
    let half = region(
        vec![
            Segment::line(p2(0.0, -5.0), p2(0.0, 5.0)),
            Segment::arc(
                p2(0.0, 0.0),
                p2(0.0, 5.0),
                p2(0.0, -5.0),
                scx_num::frame::Sense::Forward,
            ),
        ],
        vec![],
    );
    let m = revolve(&half, &xy(0.0), Turn::Full, &mut PlainCx::new().cx(&doc())).unwrap();
    solid(&m.body);
    close(volume(&m.body), 4.0 / 3.0 * PI * 125.0, 1e-9, "sphere");
    assert_eq!(m.faces.walls[0][0], Wall::OnAxis);
    let arc_faces = wall_faces(&m.faces.walls[0][1..]);
    assert!(!arc_faces.is_empty());
    assert_eq!(
        m.body.faces().count(),
        arc_faces.len(),
        "every face from the arc"
    );
    let sq = region(
        polygon(&[[6.0, 0.0], [8.0, 0.0], [8.0, 2.0], [6.0, 2.0]]),
        vec![],
    );
    let m = revolve(
        &sq,
        &xy(0.0),
        Turn::Partial {
            from: 0.0,
            to: FRAC_PI_2,
        },
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    close(volume(&m.body), FRAC_PI_2 * 7.0 * 4.0, 1e-9, "quarter ring");
    let mut all = wall_faces(&m.faces.walls[0]);
    assert_eq!(all.len(), 4);
    all.extend([m.faces.start.unwrap(), m.faces.end.unwrap()]);
    distinct(&all);
    assert_eq!(m.body.faces().count(), 6);
}

/// `a_loft_and_a_screw_sweep_name_their_ends`: a 10 x 10 square lofted to itself 8 up is the
/// prism 800, its caps and four walls; a 0.4 square tooth at radius 4 screwed three turns of
/// pitch 1 about z is Pappus's `0.16 x 2 pi 4.2 x 3`, with its end caps.
#[test]
fn a_loft_and_a_screw_sweep_name_their_ends() {
    let sq = || polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]);
    let m = loft(
        &[Section::new(xy(0.0), sq()), Section::new(xy(8.0), sq())],
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    close(volume(&m.body), 800.0, 1e-12, "loft");
    assert!(m.faces.start.is_some() && m.faces.end.is_some());
    assert_eq!(m.faces.walls.len(), 4);
    let tooth = region(
        polygon(&[[4.0, 0.0], [4.4, 0.0], [4.4, 0.4], [4.0, 0.4]]),
        vec![],
    );
    let m = screw(
        &tooth,
        &xz(),
        ScrewAxis::of(&xz()),
        &Screw {
            pitch: 1.0,
            turns: 3.0,
            law: vec![],
        },
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    close(volume(&m.body), 0.16 * TAU * 4.2 * 3.0, 1e-9, "screw");
    assert!(!m.faces.start.is_empty() && !m.faces.end.is_empty());
}

/// `a_sweep_keeps_a_profile_off_its_path_where_it_lies`: a disc of radius 2, 5 beside a
/// quarter arc of radius 20 about (-20, 0, 0): Pappus at 25.
#[test]
fn a_sweep_keeps_a_profile_off_its_path_where_it_lies() {
    let disc = region(super::circle([5.0, 0.0], 2.0), vec![]);
    let pieces = [arc(
        Point3::ORIGIN,
        p3(-20.0, 0.0, 0.0),
        -Vec3::Y,
        FRAC_PI_2,
    )];
    let m = sweep(
        &disc,
        &xy(0.0),
        &path(&pieces),
        &plain(),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    close(
        volume(&m.body),
        PI * 4.0 * (FRAC_PI_2 * 25.0),
        1e-9,
        "bent tube",
    );
}

/// `a_sweep_twists_scales_and_follows_rails_through_stations`: a 10 x 10 square twisted a
/// quarter turn up 40 keeps its area, 4000, its caps and a wall per segment; a disc of radius 5
/// scaled to 10 up 30, or between one or two rails that widen as much, is the frustum
/// `30/3 pi (25 + 100 + 50)`.
#[test]
fn a_sweep_twists_scales_and_follows_rails_through_stations() {
    let square = region(
        polygon(&[[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]]),
        vec![],
    );
    let up = path(&[line(Point3::ORIGIN, p3(0.0, 0.0, 40.0))]);
    let m = sweep(
        &square,
        &xy(0.0),
        &up,
        &shaped(FRAC_PI_2, 1.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    close(volume(&m.body), 4000.0, 1e-6, "twisted square");
    let mut all: Vec<_> = m
        .faces
        .walls
        .iter()
        .flat_map(|p| wall_faces(&p[0]))
        .collect();
    assert_eq!(all.len(), 4);
    all.extend([
        *m.faces.start.first().unwrap(),
        *m.faces.end.first().unwrap(),
    ]);
    distinct(&all);
    let disc = region(super::circle([0.0, 0.0], 5.0), vec![]);
    let frustum = 30.0 / 3.0 * PI * (25.0 + 100.0 + 50.0);
    let short = path(&[line(Point3::ORIGIN, p3(0.0, 0.0, 30.0))]);
    let m = sweep(
        &disc,
        &xy(0.0),
        &short,
        &shaped(0.0, 2.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    close(volume(&m.body), frustum, 1e-6, "end scale");
    let rail = |x: f64| Rail::Line {
        from: p3(x, 0.0, 0.0),
        to: p3(2.0 * x, 0.0, 30.0),
    };
    for rails in [Rails::One(rail(5.0)), Rails::Two(rail(5.0), rail(-5.0))] {
        let m = sweep(
            &disc,
            &xy(0.0),
            &short,
            &PathFrame::Railed {
                rails,
                fit: RailFit::Scale,
            },
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        solid(&m.body);
        close(volume(&m.body), frustum, 1e-6, "rails");
    }
}

/// SolidCraft's `bar_section`: the 8 x 5 rectangle about the origin.
fn bar() -> scx_planar::Region {
    region(
        polygon(&[[-4.0, -2.5], [4.0, -2.5], [4.0, 2.5], [-4.0, 2.5]]),
        vec![],
    )
}

/// `a_sweep_round_a_corner_meets_in_a_mitre_and_names_every_wall`: the bar 30 up then 40
/// across, mitred: the outer side gains what the inner loses, `V = A (l1 + l2)` = 2800. The
/// start and end caps, a wall per segment on each leg, and every face a plane.
#[test]
fn a_sweep_round_a_corner_meets_in_a_mitre_and_names_every_wall() {
    let pieces = [
        line(Point3::ORIGIN, p3(0.0, 0.0, 30.0)),
        line(p3(0.0, 0.0, 30.0), p3(40.0, 0.0, 30.0)),
    ];
    let m = sweep(
        &bar(),
        &xy(0.0),
        &path(&pieces),
        &plain(),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    close(volume(&m.body), 2800.0, 1e-12, "mitred bar");
    assert!(m.faces.start.len() == 1 && m.faces.end.len() == 1);
    for (leg, p) in m.faces.walls.iter().enumerate() {
        assert_eq!(wall_faces(&p[0]).len(), 4, "leg {leg}");
    }
    assert_eq!(planes(&m.body), m.body.faces().count());
}

/// `a_sweep_round_a_closed_path_of_arcs_that_turn_both_ways_keeps_its_volume` (#19621): a
/// closed path of tangent arcs, a six-lobed flower round (60, 60): six lobes of radius 12 about
/// the points 30 from the centre at 0, 60, ... degrees and six valleys of radius `d - 12` about
/// the points 40 from it at 30, 90, ..., `d` the lobe-to-valley centre distance. An 8 x 25
/// rectangle square to the path and centred on it, every radius more than its half-width 4:
/// Pappus, `200 L`, `L = 6 (12 (2 pi - 2 alpha) + 2 (d - 12) beta)` = 277.22588372877.
/// Started at a join and half way round a lobe.
#[test]
fn a_sweep_round_a_closed_path_of_arcs_that_turn_both_ways_keeps_its_volume() {
    let centre = p3(60.0, 60.0, 0.0);
    let at = |r: f64, deg: f64| {
        let (s, c) = fmath::sin_cos(deg.to_radians());
        centre + Vec3::new(r * c, r * s, 0.0)
    };
    let d = (2500.0 - 1200.0 * 3.0_f64.sqrt()).sqrt();
    let alpha = fmath::acos((900.0 + d * d - 1600.0) / (60.0 * d));
    let beta = fmath::acos((1600.0 + d * d - 900.0) / (80.0 * d));
    let length = 6.0 * (12.0 * (TAU - 2.0 * alpha) + 2.0 * (d - 12.0) * beta);
    close(length, 277.225_883_728_77, 1e-12, "the flower's length");
    let lobe = |k: usize| at(30.0, 60.0 * k as f64);
    let valley = |k: usize| at(40.0, 30.0 + 60.0 * k as f64);
    let touch = |k: usize, j: usize| {
        let (p, q) = (lobe(k), valley(j));
        p + (q - p) * (12.0 / d)
    };
    let round_from = |first: usize| {
        let mut v = Vec::new();
        for i in 0..6 {
            let k = (first + i) % 6;
            v.push(arc(
                touch(k, (k + 5) % 6),
                lobe(k),
                Vec3::Z,
                TAU - 2.0 * alpha,
            ));
            v.push(arc(touch(k, k), valley(k), -Vec3::Z, 2.0 * beta));
        }
        v
    };
    let rect = region(
        polygon(&[[-4.0, -12.5], [4.0, -12.5], [4.0, 12.5], [-4.0, 12.5]]),
        vec![],
    );
    let swept = |pieces: &[scx_make::Piece], start: Point3, along: Vec3| {
        let m = sweep(
            &rect,
            &plane(start, Vec3::Z.cross(along), Vec3::Z),
            &path(pieces),
            &plain(),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        solid(&m.body);
        volume(&m.body)
    };
    let start = touch(0, 5);
    let along = Vec3::Z
        .cross(start - lobe(0))
        .normalized()
        .unwrap()
        .as_vec();
    close(
        swept(&round_from(0), start, along),
        200.0 * length,
        1e-9,
        "from a join",
    );
    let mid = at(42.0, 0.0);
    let mut from_mid = vec![arc(mid, lobe(0), Vec3::Z, PI - alpha)];
    from_mid.extend(round_from(0).into_iter().skip(1));
    from_mid.push(arc(touch(0, 5), lobe(0), Vec3::Z, PI - alpha));
    close(
        swept(&from_mid, mid, Vec3::Y),
        200.0 * length,
        1e-9,
        "from mid-lobe",
    );
}

/// `a_loft_to_a_point_is_a_pyramid`: a 20 x 20 square to the point 15 above its centre, the
/// pyramid 2000, its base cap and a wall per segment.
#[test]
fn a_loft_to_a_point_is_a_pyramid() {
    let sq = polygon(&[[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0]]);
    let m = loft_to_point(
        &[Section::new(xy(0.0), sq)],
        p3(0.0, 0.0, 15.0),
        LoftEnd::Free,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    close(volume(&m.body), 2000.0, 1e-12, "pyramid");
    assert!(m.faces.start.is_some() && m.faces.end.is_none());
    let mut all = m.faces.walls.clone();
    assert_eq!(all.len(), 4);
    all.push(m.faces.start.unwrap());
    distinct(&all);
    assert_eq!(m.body.faces().count(), 5);
}

/// The ring of outer radius `outer` about a bore of radius `bore`, both about the origin.
fn ring(outer: f64, bore: f64) -> scx_planar::Region {
    region(
        super::circle([0.0, 0.0], outer),
        vec![super::circle([0.0, 0.0], bore)],
    )
}

/// The faces of `b` on a cylinder about the z axis of radius `r`.
fn z_cylinders(b: &scx_brep::Brep, r: f64) -> usize {
    b.faces()
        .filter(|f| match f.surface() {
            Surface::Cylinder(c) => {
                (c.radius().mm() - r).abs() < 1e-9
                    && c.frame().z().as_vec().cross(Vec3::Z).length() < 1e-12
                    && Vec3::new(c.frame().origin().x, c.frame().origin().y, 0.0).length() < 1e-9
            }
            _ => false,
        })
        .count()
}

/// `a_twisted_sweep_builds_circles_about_its_path_as_exact_cylinders` (solidcore#2184): a tube
/// r 2.5 / 1.5 swept 1.25 up z with a twist turns each circle onto itself, so its walls are the
/// exact cylinders, and joined with the tube r 2 / 1.5 extruded over z -2..3 it is one body,
/// `pi (1.75 x 5 + 4 x 1.25 - 1.75 x 1.25)`. A hexagon (circumradius 2.5) with the same bore
/// twisted 30 degrees: its bore is the exact cylinder.
#[test]
fn a_twisted_sweep_builds_circles_about_its_path_as_exact_cylinders() {
    let a = extrude(
        &ring(2.0, 1.5),
        &xy(0.0),
        Span::new(mm(-2.0), mm(3.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let up = path(&[line(Point3::ORIGIN, p3(0.0, 0.0, 1.25))]);
    let union = |b: &scx_brep::Brep| {
        scx_boolean::boolean(
            &a,
            b,
            scx_boolean::BooleanOp::Union,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body
    };
    let want = PI * (1.75 * 5.0 + 4.0 * 1.25 - 1.75 * 1.25);
    for deg in [10.0_f64, 16.0, 18.0, 20.0, 30.0] {
        let m = sweep(
            &ring(2.5, 1.5),
            &xy(0.0),
            &up,
            &shaped(deg.to_radians(), 1.0),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        solid(&m.body);
        let (bore, rim) = (z_cylinders(&m.body, 1.5), z_cylinders(&m.body, 2.5));
        assert!(bore >= 1 && rim >= 1, "{deg} deg: {bore} {rim}");
        assert_eq!(
            m.body.faces().count(),
            2 + bore + rim,
            "{deg} deg: every wall is a cylinder"
        );
        let joined = union(&m.body);
        solid(&joined);
        assert_eq!(
            joined.regions().filter(|r| r.is_solid()).count(),
            1,
            "{deg} deg: one solid"
        );
        close(volume(&joined), want, 1e-9, &format!("{deg} deg join"));
        assert!(
            z_cylinders(&joined, 1.5) >= 1,
            "{deg} deg: the bore is a cylinder"
        );
    }
    let hex: Vec<[f64; 2]> = (0..6)
        .map(|i| {
            let (s, c) = fmath::sin_cos(f64::from(i) * PI / 3.0);
            [2.5 * c, 2.5 * s]
        })
        .collect();
    let hexed = region(polygon(&hex), vec![super::circle([0.0, 0.0], 1.5)]);
    let m = sweep(
        &hexed,
        &xy(0.0),
        &up,
        &shaped(30.0_f64.to_radians(), 1.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    let hex_area = 1.5 * 3.0_f64.sqrt() * 6.25;
    close(
        volume(&m.body),
        (hex_area - PI * 2.25) * 1.25,
        1e-6,
        "twisted hexagon",
    );
    assert_eq!(z_cylinders(&m.body, 1.5), 1, "the bore is a cylinder");
    let joined = union(&m.body);
    solid(&joined);
    close(
        volume(&joined),
        PI * 1.75 * 5.0 + (hex_area - PI * 2.25) * 1.25 - PI * 1.75 * 1.25,
        1e-6,
        "hexagon join",
    );
}

/// `a_twisted_sweep_builds_circles_about_its_path_as_exact_cylinders`, its last case: a circle
/// of radius 1 off the path's line, twisted 30 degrees up 1.25, is skinned, no cylinder, and
/// keeps its area along the path: `pi 1.25`.
#[test]
fn a_twisted_circle_off_the_path_is_skinned() {
    let up = path(&[line(Point3::ORIGIN, p3(0.0, 0.0, 1.25))]);
    let off = region(super::circle([0.5, 0.0], 1.0), vec![]);
    let m = sweep(
        &off,
        &xy(0.0),
        &up,
        &shaped(30.0_f64.to_radians(), 1.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    assert!(
        m.body
            .faces()
            .all(|f| !matches!(f.surface(), Surface::Cylinder(_)))
    );
    close(
        volume(&m.body),
        PI * 1.25,
        1e-6,
        "twisted circle off the axis",
    );
}

/// The triangle of `a_sweep_follows_the_whole_path_from_a_profile_drawn_part_way_along_it`.
fn triangle() -> scx_planar::Region {
    region(polygon(&[[-22.0, 0.0], [-18.0, 0.0], [-22.0, 4.0]]), vec![])
}

/// `a_sweep_follows_the_whole_path_from_a_profile_drawn_part_way_along_it`, the cases
/// `sweep.rs` does not hold (it holds the triangle half way up the line): drawn half way round
/// the arc it sweeps the body drawn at the start sweeps (the 12-06 ruling: SolidCraft's body),
/// both Full-clean (row PF3082: the check's beside bound, PF3423). The profile beside the path
/// is `a_sweep_from_a_profile_beside_the_path_travels_ahead_of_it`.
#[test]
fn a_sweep_follows_the_whole_path_from_a_profile_drawn_part_way_along_it() {
    let pieces = [
        line(p3(-20.0, -15.0, 0.0), p3(-20.0, 15.0, 0.0)),
        arc(
            p3(-20.0, 15.0, 0.0),
            p3(-15.0, 15.0, 0.0),
            -Vec3::Z,
            FRAC_PI_2,
        ),
    ];
    let at = |y: f64| plane(p3(0.0, y, 0.0), Vec3::X, Vec3::Z);
    let made = |f: &Frame| {
        let m = sweep(
            &triangle(),
            f,
            &path(&pieces),
            &plain(),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        solid(&m.body);
        m.body
    };
    let want = made(&at(-15.0));
    let (wv, wb) = (volume(&want), bounds(&want));
    let mid_arc = {
        let (c, a) = (p3(-15.0, 15.0, 0.0), FRAC_PI_2 / 2.0);
        let (s, co) = fmath::sin_cos(a);
        // a quarter of the arc's turn about -z
        let turn = |v: Vec3| Vec3::new(v.x * co + v.y * s, v.y * co - v.x * s, v.z);
        let pl = at(15.0);
        plane(c + turn(pl.origin() - c), turn(*pl.x()), turn(*pl.y()))
    };
    let got = made(&mid_arc);
    close(volume(&got), wv, 1e-9, "half way round the arc");
    let gb = bounds(&got);
    assert!(
        gb.0.distance(wb.0) < 1e-6 && gb.1.distance(wb.1) < 1e-6,
        "{gb:?} vs {wb:?}"
    );
}

/// The beside-the-path case of
/// `a_sweep_follows_the_whole_path_from_a_profile_drawn_part_way_along_it`: the profile on
/// x = -10, whose plane never meets the path (5 past the arc's end, turned as the path is
/// there), travels 5 ahead of the path all along: its box runs from y = -10 to
/// `15 + sqrt(7^2 + 5^2)` and out to x = -10. It is carried back from the path's end, its
/// nearest point (PF3443, the pin's `at_path_start`); carried from where it lies instead, the
/// first leg would move it in its own plane and sweep nothing (the crossing law's refusal).
/// The volume is Pappus's: the triangle (area 8) moved 30 along the line, then turned a
/// quarter about the arc's axis, its centroid `17/3` along the plane from the axis's foot
/// and 5 off it: `8 (30 + (pi/2) 17/3)`, the offset off the plane adding nothing (each
/// section's point moves square to it by its distance along the plane).
#[test]
fn a_sweep_from_a_profile_beside_the_path_travels_ahead_of_it() {
    let pieces = [
        line(p3(-20.0, -15.0, 0.0), p3(-20.0, 15.0, 0.0)),
        arc(
            p3(-20.0, 15.0, 0.0),
            p3(-15.0, 15.0, 0.0),
            -Vec3::Z,
            FRAC_PI_2,
        ),
    ];
    let made = |f: &Frame| {
        let m = sweep(
            &triangle(),
            f,
            &path(&pieces),
            &plain(),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        solid(&m.body);
        m.body
    };
    let beside = plane(p3(-10.0, 0.0, 0.0), -Vec3::Y, Vec3::Z);
    let body = made(&beside);
    close(
        volume(&body),
        8.0 * (30.0 + FRAC_PI_2 * 17.0 / 3.0),
        1e-9,
        "beside the path",
    );
    let b = bounds(&body);
    let (lo, hi) = (
        p3(-22.0, -10.0, 0.0),
        p3(-10.0, 15.0 + 74.0_f64.sqrt(), 4.0),
    );
    assert!(
        b.0.distance(lo) < 1e-6 && b.1.distance(hi) < 1e-6,
        "beside the path: {b:?} vs {lo:?}..{hi:?}"
    );
}

/// `a_sweep_run_that_curls_back_behind_its_mitre_keeps_its_end` (#13543): up 9, right 12, up
/// 9, then half a turn of radius 10 back to the left, tangent to the last line. The arc's last
/// 49 degrees lie behind the mitre at (12, 9) and must not be cut away. A 1.5 x 1.5 square,
/// symmetric, so the mitres trade what they add and take: `V = 2.25 (30 + 10 pi)`, and the
/// box from (-8.75, 0, -0.75) to (12.75, 28.75, 0.75).
#[test]
fn a_sweep_run_that_curls_back_behind_its_mitre_keeps_its_end() {
    let start = plane(Point3::ORIGIN, Vec3::Z, Vec3::X);
    let square = region(
        polygon(&[[-0.75, -0.75], [0.75, -0.75], [0.75, 0.75], [-0.75, 0.75]]),
        vec![],
    );
    let pieces = [
        line(Point3::ORIGIN, p3(0.0, 9.0, 0.0)),
        line(p3(0.0, 9.0, 0.0), p3(12.0, 9.0, 0.0)),
        line(p3(12.0, 9.0, 0.0), p3(12.0, 18.0, 0.0)),
        arc(p3(12.0, 18.0, 0.0), p3(2.0, 18.0, 0.0), Vec3::Z, PI),
    ];
    let m = sweep(
        &square,
        &start,
        &path(&pieces),
        &plain(),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    close(
        volume(&m.body),
        2.25 * (30.0 + 10.0 * PI),
        1e-9,
        "curled run",
    );
    let b = bounds(&m.body);
    let (lo, hi) = (p3(-8.75, 0.0, -0.75), p3(12.75, 28.75, 0.75));
    assert!(b.0.distance(lo) < 1e-6 && b.1.distance(hi) < 1e-6, "{b:?}");
}

/// `a_ring_swept_round_a_cylinders_rim_edge_keeps_its_hole_empty`: a ring (outer radius 2,
/// bore 1) square to the top rim of a cylinder of radius 10, swept round the rim: Pappus,
/// `2 pi 10 x pi (2^2 - 1^2)`, the hole's tube taken away, not added; the disc `2 pi 10 x 4 pi`.
/// (SolidCraft reads the rim as SMLib's rational Bezier spans; scx's rim is its circle, read
/// off the made cylinder's edge.)
#[test]
fn a_ring_swept_round_a_cylinders_rim_edge_keeps_its_hole_empty() {
    let cyl = cylinder(&xy(0.0), mm(10.0), mm(5.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let rim = cyl
        .body
        .edges()
        .find_map(|e| match e.shape() {
            scx_brep::EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                ..
            } if (c.frame().origin().z - 5.0).abs() < 1e-9 => Some(*c),
            _ => None,
        })
        .unwrap();
    let centre = rim.frame().origin();
    let start = centre + rim.frame().x().as_vec() * 10.0;
    let axis = rim.frame().z().as_vec();
    let rim_path = path(&[arc(start, centre, axis, TAU)]);
    let t = axis.cross(start - centre).normalized().unwrap().as_vec();
    let profile_plane = Frame::new(start, t, Vec3::Z.cross(t)).unwrap();
    for (r, want) in [
        (ring(2.0, 1.0), 2.0 * PI * PI * 10.0 * 3.0),
        (
            region(super::circle([0.0, 0.0], 2.0), vec![]),
            2.0 * PI * PI * 10.0 * 4.0,
        ),
    ] {
        let m = sweep(
            &r,
            &profile_plane,
            &rim_path,
            &plain(),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        solid(&m.body);
        close(volume(&m.body), want, 1e-9, "round the rim");
    }
}

/// `fast_cylinder_rejects_invalid_inputs`: a radius or height not finite or not above the
/// resolution is refused by name; a frame at a point not finite cannot be made. (The zero and
/// NaN axes are unrepresentable: a `Frame`'s axes are units. scx has no upper size bound, so
/// SolidCraft's 1e7 refusals are not held: `round.rs::far_cylinders_build_closed_and_valid`.)
#[test]
fn fast_cylinder_rejects_invalid_inputs() {
    assert!(Frame::new(p3(f64::INFINITY, 0.0, 0.0), Vec3::Z, Vec3::X).is_none());
    assert!(Vec3::new(f64::NAN, 0.0, 1.0).normalized().is_none());
    assert!(Vec3::new(0.0, 0.0, 0.0).normalized().is_none());
    let refused = |r: f64, h: f64| {
        cylinder(&xy(0.0), mm(r), mm(h), &mut PlainCx::new().cx(&doc())).unwrap_err()
    };
    for r in [0.0, -2.0, 1e-6, 1e-5, f64::NAN, f64::INFINITY] {
        let e = refused(r, 10.0);
        assert!(
            matches!(
                e,
                MakeError::Refused(Refusal::Size {
                    dimension: Dimension::Radius,
                    ..
                })
            ),
            "radius {r}: {e:?}"
        );
    }
    for h in [0.0, 5e-7, -5e-7, f64::NAN, f64::INFINITY, -1e7] {
        let e = refused(5.0, h);
        assert!(
            matches!(
                e,
                MakeError::Refused(Refusal::Size {
                    dimension: Dimension::Height,
                    ..
                })
            ),
            "height {h}: {e:?}"
        );
    }
}

/// `fast_torus_rejects_invalid_inputs`: a minor radius not finite or not above the resolution,
/// a major radius not finite, and a minor radius past the major one (the torus crosses its
/// axis) are refused by name; a centre not finite cannot be made.
#[test]
fn fast_torus_rejects_invalid_inputs() {
    let refused = |big: f64, small: f64| {
        torus(&xy(0.0), mm(big), mm(small), &mut PlainCx::new().cx(&doc())).unwrap_err()
    };
    for (big, small) in [(10.0, 0.0), (10.0, -1.0), (10.0, f64::INFINITY)] {
        let e = refused(big, small);
        assert!(
            matches!(
                e,
                MakeError::Refused(Refusal::Size {
                    dimension: Dimension::Minor,
                    ..
                })
            ),
            "{big} {small}: {e:?}"
        );
    }
    let e = refused(f64::NAN, 1.0);
    assert!(
        matches!(
            e,
            MakeError::Refused(Refusal::Size {
                dimension: Dimension::Major,
                ..
            })
        ),
        "{e:?}"
    );
    let e = refused(4.0, 5.0);
    assert!(
        matches!(e, MakeError::Refused(Refusal::SelfIntersecting { .. })),
        "{e:?}"
    );
    assert!(Frame::new(p3(f64::NAN, 0.0, 0.0), Vec3::Z, Vec3::X).is_none());
}

/// `fast_torus_rejects_invalid_inputs`, its horn torus (minor radius equal to the major): the
/// tube meets itself at the axis. SolidCraft and the pin refuse it; scx builds it (`MK4b`), a
/// closed solid whose one pinch is the pole, and its Full check names exactly that: one
/// `VertexNotManifold` of two pieces at the frame's origin, nothing else and nothing
/// undecided (12-06 pinched pole; recorded difference `check-passes-non-manifold-vertex`,
/// docs/12; PF3079 ruling 12-12). Refusing here would leave torus, revolve and offset
/// disagreeing on one solid.
#[test]
fn a_horn_torus_builds_with_its_pole_named() {
    let d = doc();
    let m = torus(&xy(0.0), mm(5.0), mm(5.0), &mut PlainCx::new().cx(&d)).unwrap();
    let r = check(&m.body, &mut PlainCx::new().cx(&d), Scope::Full).unwrap();
    assert_eq!(r.class, Class::Solid, "{r:?}");
    assert!(r.undecided.is_empty(), "{r:?}");
    let [Finding::VertexNotManifold { vertex, pieces: 2 }] = r.list[..] else {
        panic!("{r:?}");
    };
    let pole = m.body.vertex(vertex).unwrap().point();
    assert!(pole.distance(Point3::ORIGIN) < 1e-12, "{pole:?}");
}

/// `a_piece_in_halves_stays_in_halves_at_a_matched_tangent_joint`: each section a rectangle
/// 5 high whose bottom steps up 0.2 along the S cubic (0, 0), (10, 0), (0, 0.2), (10, 0.2)
/// after a line tangent to it, 10 long in the first section (z = 0) and 20 in the second
/// (z = 10). Lofted piece by piece, each section's area is `5 lead + C` (C the rest's, the
/// same in both), linear in the lead, so the ruled solid's middle section is the lead-15 one
/// and `V = 10 (A0 + A1) / 2`. Full-clean, five walls and two caps.
#[test]
#[ignore = "PF3081: the loft pairs a tangent joint by length share, not with its counterpart"]
fn a_piece_in_halves_stays_in_halves_at_a_matched_tangent_joint() {
    let q = [[0.0, 0.0], [10.0, 0.0], [0.0, 0.2], [10.0, 0.2]];
    let section = |z: f64, lead: f64| {
        let segs = vec![
            Segment::line(p2(-lead, 0.0), p2(0.0, 0.0)),
            Segment::cubic(p2(0.0, 0.0), p2(10.0, 0.0), p2(0.0, 0.2), p2(10.0, 0.2)),
            Segment::line(p2(10.0, 0.2), p2(10.0, 5.0)),
            Segment::line(p2(10.0, 5.0), p2(-lead, 5.0)),
            Segment::line(p2(-lead, 5.0), p2(-lead, 0.0)),
        ];
        // the area by Green's theorem, segment by segment
        let lines = [
            ([-lead, 0.0], [0.0, 0.0]),
            ([10.0, 0.2], [10.0, 5.0]),
            ([10.0, 5.0], [-lead, 5.0]),
            ([-lead, 5.0], [-lead, 0.0]),
        ];
        let area = cubic_area(q)
            + lines
                .iter()
                .map(|(a, b)| 0.5 * (a[0] * b[1] - a[1] * b[0]))
                .sum::<f64>();
        (Section::new(xy(z), segs), area)
    };
    let (s0, a0) = section(0.0, 10.0);
    let (s1, a1) = section(10.0, 20.0);
    let m = loft(
        &[s0, s1],
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    assert_eq!(m.faces.walls.len(), 5);
    assert_eq!(m.body.faces().count(), 7);
    close(volume(&m.body), 10.0 * (a0 + a1) / 2.0, 1e-9, "volume");
}

/// `closed_path_with_arcs_and_corners_and_out_of_plane_profile_keeps_whole_body` (#23185): a
/// closed path in z = 0 with two R4.5 arcs and two sharp corners, swept with an eave profile
/// 489 below the path's plane (in the xz plane). Pappus on each piece: the trapezoid
/// `h(u) = 0.5 + u`, `u` in `[0, 6.5]` out from the path, `A = 24.375`,
/// `I1 = int u h(u) du = 0.25 6.5^2 + 6.5^3 / 3`; straights `A L`, each arc
/// `pi/2 (4.5 A + I1)`, and each of the two sharp corners, mitred, `2 I1` (a point `u` out on
/// the outside runs `u` further along each leg).
/// The body is symmetric in x = 0, its box x within 176, y from -148 to 176.
#[test]
fn closed_path_with_arcs_and_corners_and_out_of_plane_profile_keeps_whole_body() {
    // drawn clockwise, so the path leaves the profile along its plane's normal, -y
    let pieces = [
        line(p3(169.5, 0.0, 0.0), p3(169.5, -141.5, 0.0)),
        line(p3(169.5, -141.5, 0.0), p3(-169.5, -141.5, 0.0)),
        line(p3(-169.5, -141.5, 0.0), p3(-169.5, 165.0, 0.0)),
        arc(
            p3(-169.5, 165.0, 0.0),
            p3(-165.0, 165.0, 0.0),
            -Vec3::Z,
            FRAC_PI_2,
        ),
        line(p3(-165.0, 169.5, 0.0), p3(165.0, 169.5, 0.0)),
        arc(
            p3(165.0, 169.5, 0.0),
            p3(165.0, 165.0, 0.0),
            -Vec3::Z,
            FRAC_PI_2,
        ),
        line(p3(169.5, 165.0, 0.0), p3(169.5, 0.0, 0.0)),
    ];
    let profile = region(
        polygon(&[
            [169.5, -488.5],
            [169.5, -489.0],
            [176.0, -489.0],
            [176.0, -482.0],
        ]),
        vec![],
    );
    let area = 24.375;
    let first = 0.25 * 6.5 * 6.5 + 6.5 * 6.5 * 6.5 / 3.0;
    let straight = 165.0 + 330.0 + 306.5 + 339.0 + 141.5;
    let want = area * straight + PI * (4.5 * area + first) + 4.0 * first;
    let m = sweep(
        &profile,
        &xz(),
        &path(&pieces),
        &plain(),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    let got = super::mass_of(&m.body);
    close(got.volume, want, 1e-9, "eave");
    let cx = got.centroid().unwrap().x;
    assert!(cx.abs() < 1e-7, "centroid x {cx}");
    let b = bounds(&m.body);
    assert!(
        (b.0.x + 176.0).abs() < 1e-6
            && (b.1.x - 176.0).abs() < 1e-6
            && (b.0.y + 148.0).abs() < 1e-6
            && (b.1.y - 176.0).abs() < 1e-6,
        "{b:?}"
    );
}

/// `closed_path_with_inside_offset_and_out_of_plane_profile_mitres_cleanly`: a 4 x 4 square
/// 200 above the path's plane, inside the path (x 26 to 30 at the start, the arcs' radius 10
/// more than 4): its centroid 2 inside, straights 200, two quarter arcs at centroid radius 8,
/// and two sharp inner corners each losing `2 x 2`: `16 (200 + 8 pi - 8)`, symmetric in x.
#[test]
fn closed_path_with_inside_offset_and_out_of_plane_profile_mitres_cleanly() {
    // drawn clockwise, so the path leaves the profile along its plane's normal, -y
    let pieces = [
        line(p3(30.0, 0.0, 0.0), p3(30.0, -30.0, 0.0)),
        line(p3(30.0, -30.0, 0.0), p3(-30.0, -30.0, 0.0)),
        line(p3(-30.0, -30.0, 0.0), p3(-30.0, 20.0, 0.0)),
        arc(
            p3(-30.0, 20.0, 0.0),
            p3(-20.0, 20.0, 0.0),
            -Vec3::Z,
            FRAC_PI_2,
        ),
        line(p3(-20.0, 30.0, 0.0), p3(20.0, 30.0, 0.0)),
        arc(
            p3(20.0, 30.0, 0.0),
            p3(20.0, 20.0, 0.0),
            -Vec3::Z,
            FRAC_PI_2,
        ),
        line(p3(30.0, 20.0, 0.0), p3(30.0, 0.0, 0.0)),
    ];
    let profile = region(
        polygon(&[[26.0, 200.0], [30.0, 200.0], [30.0, 204.0], [26.0, 204.0]]),
        vec![],
    );
    let m = sweep(
        &profile,
        &xz(),
        &path(&pieces),
        &plain(),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    let got = super::mass_of(&m.body);
    close(
        got.volume,
        16.0 * (200.0 + PI * 8.0 - 8.0),
        1e-9,
        "inside offset",
    );
    assert!(
        got.centroid().unwrap().x.abs() < 1e-7,
        "{:?}",
        got.centroid()
    );
}

/// The distinct faces segment `k` of loop `l` sweeps along the whole path.
fn faces_of(walls: &[Vec<Vec<Wall>>], l: usize, k: usize) -> usize {
    let mut all: Vec<scx_brep::FaceId> = walls
        .iter()
        .flat_map(|piece| wall_faces(core::slice::from_ref(&piece[l][k])))
        .collect();
    all.sort_unstable();
    all.dedup();
    all.len()
}

/// `record_tests.rs::sweeps_along_paths`, its exact paths: a 4 x 4 square (drawn backwards from
/// another corner) along a line of 10 and a quarter turn of radius 20 makes a wall per segment
/// along each piece, `16 (10 + 10 pi)` (Pappus). A 6 x 6 square round a 2 x 2 hole (drawn the
/// other way) along two legs of 20 at a right corner: the corner turns it about y, so each side
/// at a constant y sweeps one plane over both legs (SolidCraft's one L-shaped face; here a face
/// per leg, both in that plane) and each at a constant x two planes;
/// mitred with the centroid on the path, `32 x 40`. (Its point path and coil are
/// `scx-paths`'s `sc_b15_paths.rs`.)
#[test]
fn sweeps_along_paths_name_a_wall_per_segment_per_piece() {
    let sq = region(
        polygon(&[[2.0, -2.0], [-2.0, -2.0], [-2.0, 2.0], [2.0, 2.0]]),
        vec![],
    );
    let pieces = [
        line(Point3::ORIGIN, p3(0.0, 0.0, 10.0)),
        arc(p3(0.0, 0.0, 10.0), p3(20.0, 0.0, 10.0), Vec3::Y, FRAC_PI_2),
    ];
    let m = sweep(
        &sq,
        &xy(0.0),
        &path(&pieces),
        &plain(),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    assert!(m.faces.start.len() == 1 && m.faces.end.len() == 1);
    for k in 0..4 {
        assert_eq!(faces_of(&m.faces.walls, 0, k), 2, "segment {k}");
    }
    close(
        volume(&m.body),
        16.0 * (10.0 + 10.0 * PI),
        1e-9,
        "line and quarter turn",
    );
    let holed = region(
        polygon(&[[-3.0, -3.0], [3.0, -3.0], [3.0, 3.0], [-3.0, 3.0]]),
        vec![polygon(&[
            [-1.0, 1.0],
            [-1.0, -1.0],
            [1.0, -1.0],
            [1.0, 1.0],
        ])],
    );
    let legs = [
        line(Point3::ORIGIN, p3(0.0, 0.0, 20.0)),
        line(p3(0.0, 0.0, 20.0), p3(20.0, 0.0, 20.0)),
    ];
    let m = sweep(
        &holed,
        &xy(0.0),
        &path(&legs),
        &plain(),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    let got: Vec<usize> = [
        (0, 0),
        (0, 1),
        (0, 2),
        (0, 3),
        (1, 0),
        (1, 1),
        (1, 2),
        (1, 3),
    ]
    .iter()
    .map(|&(l, k)| faces_of(&m.faces.walls, l, k))
    .collect();
    // SolidCraft merged each constant-y side's two legs into one L-shaped face; scx keeps a
    // face per leg, so those sides' two faces must lie in one plane, the others' not.
    assert!(got.iter().all(|&n| n == 2), "{got:?}");
    let one_plane = |l: usize, k: usize| {
        let fs: Vec<Surface> = m
            .faces
            .walls
            .iter()
            .flat_map(|piece| wall_faces(core::slice::from_ref(&piece[l][k])))
            .map(|f| m.body.face(f).unwrap().surface().clone())
            .collect();
        match (&fs[0], &fs[1]) {
            (Surface::Plane(a), Surface::Plane(b)) => {
                a.frame()
                    .z()
                    .as_vec()
                    .cross(b.frame().z().as_vec())
                    .length()
                    < 1e-12
                    && (b.frame().origin() - a.frame().origin())
                        .dot(a.frame().z().as_vec())
                        .abs()
                        < 1e-9
            }
            _ => false,
        }
    };
    let flat: Vec<bool> = [
        (0, 0),
        (0, 1),
        (0, 2),
        (0, 3),
        (1, 0),
        (1, 1),
        (1, 2),
        (1, 3),
    ]
    .iter()
    .map(|&(l, k)| one_plane(l, k))
    .collect();
    assert_eq!(flat, [true, false, true, false, false, true, false, true]);
    close(volume(&m.body), 32.0 * 40.0, 1e-9, "cornered ring");
}
