// Written for solidcorex. Apache-2.0.
//! `sweep` with no law (research 75 MK5): line-and-arc profiles along line-and-arc paths,
//! judged against closed forms. A line piece is an extrusion (a prism's volume), an arc
//! piece a partial revolve (Pappus's volume and area), and a corner between lines a mitre:
//! a profile whose centroid is on the path sweeps its area times the path's length either
//! side, and the mitre plane is where the arms meet, so a mitred tube's volume and area are
//! the straight tube's. The mitre's own section is checked by its curves: a circle's is the
//! ellipse of semi-axes `r` and `r / cos(angle / 2)`.
//!
//! Each body is also checked for structure (two fins of opposite senses on every edge, the
//! Euler-Poincare count) and by the BR8 oracle, and each refusal by its typed error.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};
use std::collections::BTreeSet;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, FaceSide, UseGeom};
use scx_curve::Curve;
use scx_make::{
    LawFault, MakeError, Path, PathFrame, Piece, Refusal, Shape, SweepFaces, Unsupported, Wall,
    comes_back_turned, sweep, sweep_open,
};

/// The plain sweep: no law.
const PLAIN: PathFrame = PathFrame::Shaped(Shape::PLAIN);
use scx_brep::op::WarningKind;
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Polycurve, Region, Segment};
use scx_surface::Surface;
use scx_testkit::bodies::check::{Invariant, Tolerance, violations};
use scx_testkit::profile::Seg;

fn doc() -> Document {
    Document::default()
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    Vec3::new(x, y, z).normalized().unwrap()
}

/// The frame at the origin along `+z`, its x axis `+x`.
fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn segment(s: &Seg) -> Segment {
    match *s {
        Seg::Line { start, end } => Segment::line(Point2::from(start), Point2::from(end)),
        Seg::Arc {
            centre,
            start,
            end,
            ccw,
        } => {
            let sense = if ccw { Sense::Forward } else { Sense::Reversed };
            if start == end {
                let r = fmath::hypot(start[0] - centre[0], start[1] - centre[1]);
                Segment::circle(Point2::from(centre), r, sense)
            } else {
                Segment::arc(
                    Point2::from(centre),
                    Point2::from(start),
                    Point2::from(end),
                    sense,
                )
            }
        }
    }
}

fn region(loops: &[Vec<Seg>]) -> Region {
    Region::new(
        loops[0].iter().map(segment).collect(),
        loops[1..]
            .iter()
            .map(|h| h.iter().map(segment).collect())
            .collect(),
        doc().resolution(),
    )
    .unwrap()
}

fn ln(a: [f64; 2], b: [f64; 2]) -> Seg {
    Seg::Line { start: a, end: b }
}

fn arc(centre: [f64; 2], start: [f64; 2], end: [f64; 2], ccw: bool) -> Seg {
    Seg::Arc {
        centre,
        start,
        end,
        ccw,
    }
}

fn circle(c: [f64; 2], r: f64, ccw: bool) -> Seg {
    let p = [c[0] + r, c[1]];
    arc(c, p, p, ccw)
}

fn polygon(p: &[[f64; 2]]) -> Vec<Seg> {
    p.iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(&a, &b)| ln(a, b))
        .collect()
}

/// The square of side `a` about the origin.
fn square(a: f64) -> Vec<Seg> {
    let h = 0.5 * a;
    polygon(&[[-h, -h], [h, -h], [h, h], [-h, h]])
}

fn line(a: Point3, b: Point3) -> Piece {
    Piece::Line { from: a, to: b }
}

/// The polyline through `points`.
fn polyline(points: &[Point3]) -> Vec<Piece> {
    points.windows(2).map(|w| line(w[0], w[1])).collect()
}

fn path(pieces: &[Piece]) -> Path {
    Path::new(pieces, doc().resolution()).unwrap()
}

/// Line `[0, 0, 0] -> [0, 0, l1]`, then a quarter turn of radius `rho` about `+y` to
/// `[rho, 0, l1 + rho]` heading `+x`, then `l2` along `+x`.
fn bent(l1: f64, rho: f64, l2: f64) -> Vec<Piece> {
    let mut pieces = vec![line(Point3::ORIGIN, p3(0.0, 0.0, l1))];
    pieces.push(Piece::Arc {
        centre: p3(rho, 0.0, l1),
        axis: unit(0.0, 1.0, 0.0),
        start: p3(0.0, 0.0, l1),
        angle: FRAC_PI_2,
    });
    if l2 > 0.0 {
        pieces.push(line(p3(rho, 0.0, l1 + rho), p3(rho + l2, 0.0, l1 + rho)));
    }
    pieces
}

fn make(loops: &[Vec<Seg>], pieces: &[Piece]) -> (Brep, SweepFaces) {
    let m = sweep(
        &region(loops),
        &plain(),
        &path(pieces),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    (m.body, m.faces)
}

/// A corner beside an arc is cut where the two runs are equally far from both sides of the path
/// (PF11426): the body holds `right`, given to its last digit, and not `flat`, what the plane
/// halving the corner leaves (PF10913).
#[track_caller]
fn whole_at_the_corner(
    made: Result<scx_make::Made<SweepFaces>, MakeError>,
    flat: f64,
    right: f64,
    what: &str,
) -> scx_make::Made<SweepFaces> {
    let m = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let got = measure_to(&m.body, 1e-9).unwrap().volume;
    assert!(
        (got - right).abs() <= 1e-6,
        "{what}: volume {got} vs {right}"
    );
    assert!(right - flat > 2e-5, "{what}: {flat} is right");
    assert_full(&m.body, what);
    m
}

fn refusal(loops: &[Vec<Seg>], frame: &Frame, pieces: &[Piece]) -> MakeError {
    sweep(
        &region(loops),
        frame,
        &path(pieces),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err()
}

/// Two regions and `shells` shells, every edge with two fins of opposite senses, every
/// face's front outside and back in the solid, the Euler-Poincare count `chi` and the BR8
/// oracle silent.
fn assert_closed(b: &Brep, chi: i64, shells: usize) {
    assert_eq!(b.shells().len(), shells);
    for e in b.edges() {
        let f: Vec<_> = e.fins().collect();
        assert_eq!(f.len(), 2, "{:?}", e.id());
        assert_ne!(f[0].sense, f[1].sense, "{:?}", e.id());
    }
    let mut loops = 0;
    for face in b.faces() {
        assert!(!face.shell(FaceSide::Front).region().is_solid());
        assert!(face.shell(FaceSide::Back).region().is_solid());
        loops += face.loops().len();
        for u in face.uses() {
            assert!(u.bound().is_none(), "{:?}", face.id());
        }
    }
    let (f, e, v) = (b.faces().len(), b.edges().len(), b.vertices().len());
    let euler = v as i64 - e as i64 + f as i64 - (loops as i64 - f as i64);
    assert_eq!(euler, chi, "V - E + F - (L - F)");
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
}

fn measure(b: &Brep) -> Mass {
    measure_to(b, 1e-12).unwrap()
}

/// The mass to `accuracy`.
fn measure_to(b: &Brep, accuracy: f64) -> Result<Mass, scx_mass::MassError> {
    let spec = MassSpec::new(RelAccuracy::new(accuracy).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn assert_within(got: f64, error: f64, want: f64, what: &str) {
    let allowed = 1e-9 * want.abs();
    assert!(
        (got - want).abs() <= allowed && error <= allowed,
        "{what}: {got:e} (estimated error {error:e}) vs {want:e}, allowed {allowed:e}"
    );
}

/// Volume and area of `b` against `[volume, area]`.
fn assert_mass(b: &Brep, want: [f64; 2], what: &str) {
    let m = measure(b);
    assert_within(
        m.volume,
        m.error.volume,
        want[0],
        &format!("{what}: volume"),
    );
    assert_within(m.area, m.error.area, want[1], &format!("{what}: area"));
}

/// A tube of a profile of area `a` and perimeter `p`, both centroids on the path, along
/// `length` of path: the walls and, when open, two caps.
fn tube(a: f64, p: f64, length: f64, open: bool) -> [f64; 2] {
    [a * length, p * length + if open { 2.0 * a } else { 0.0 }]
}

fn kind(s: &Surface) -> &'static str {
    match s {
        Surface::Plane(_) => "plane",
        Surface::Cylinder(_) => "cylinder",
        Surface::Cone(_) => "cone",
        Surface::Sphere(_) => "sphere",
        Surface::Torus(_) => "torus",
        _ => "other",
    }
}

fn kinds(b: &Brep, walls: &[Wall]) -> Vec<&'static str> {
    walls
        .iter()
        .map(|w| match *w {
            Wall::Face(f) => kind(b.face(f).unwrap().surface()),
            Wall::OnAxis => "on axis",
            Wall::Buried => "buried",
            Wall::Split { .. } => "split",
            Wall::Pieces(_) => "pieces",
        })
        .collect()
}

/// The ellipses among the edges, by semi-axes (larger first).
fn ellipses(b: &Brep) -> Vec<[f64; 2]> {
    let mut out: Vec<[f64; 2]> = b
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Ellipse(c),
                ..
            } => {
                let (x, y) = (c.semi_x().mm(), c.semi_y().mm());
                Some([x.max(y), x.min(y)])
            }
            _ => None,
        })
        .collect();
    out.sort_by(|a, b| a[0].total_cmp(&b[0]));
    out
}

#[test]
fn straight_circle_is_a_cylinder() {
    let (b, f) = make(
        &[vec![circle([0.0, 0.0], 2.0, true)]],
        &polyline(&[Point3::ORIGIN, p3(0.0, 0.0, 10.0)]),
    );
    assert_closed(&b, 2, 2);
    assert_eq!(kinds(&b, &f.walls[0][0]), ["cylinder"]);
    assert_mass(&b, tube(4.0 * PI, 4.0 * PI, 10.0, true), "rod");
    assert!(f.start.len() == 1 && f.end.len() == 1);
}

#[test]
fn straight_matches_a_tilted_line() {
    // Off the origin and along no axis: the frame is the path's start and tangent.
    let o = p3(125.0, -212.5, 60.0);
    let d = Vec3::new(1.0, 2.0, 3.0).normalized().unwrap();
    let frame = Frame::new(o, *d, Vec3::new(-3.0, 0.5, 1.0)).unwrap();
    let m = sweep(
        &region(&[square(3.0)]),
        &frame,
        &path(&[line(o, o + *d * 7.0)]),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_closed(&m.body, 2, 2);
    assert_eq!(kinds(&m.body, &m.faces.walls[0][0]), ["plane"; 4]);
    let mm = mass(
        &m.body,
        &MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(o),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let [v, a] = tube(9.0, 12.0, 7.0, true);
    assert_within(mm.volume, mm.error.volume, v, "volume");
    assert_within(mm.area, mm.error.area, a, "area");
}

#[test]
fn quarter_arc_is_pappus() {
    let pieces = bent(0.0, 10.0, 0.0);
    let pieces = &pieces[1..];
    let length = 10.0 * FRAC_PI_2;
    let (b, f) = make(&[vec![circle([0.0, 0.0], 2.0, true)]], pieces);
    assert_closed(&b, 2, 2);
    assert_eq!(kinds(&b, &f.walls[0][0]), ["torus"]);
    assert_mass(&b, tube(4.0 * PI, 4.0 * PI, length, true), "quarter torus");

    // Off the path: the centroid at radius 8.5 (the profile's x axis points at the axis).
    let (b, f) = make(&[vec![circle([1.5, 0.0], 1.0, true)]], pieces);
    assert_closed(&b, 2, 2);
    assert_mass(
        &b,
        [PI * 8.5 * FRAC_PI_2, TAU * 8.5 * FRAC_PI_2 + 2.0 * PI],
        "off-centre torus",
    );
    assert_eq!(kinds(&b, &f.walls[0][0]), ["torus"]);

    // A rectangle off the path: cylinders either side, planes across the axis.
    let (b, f) = make(
        &[polygon(&[[0.5, -1.0], [2.5, -1.0], [2.5, 1.0], [0.5, 1.0]])],
        pieces,
    );
    assert_closed(&b, 2, 2);
    assert_eq!(
        kinds(&b, &f.walls[0][0]),
        ["plane", "cylinder", "plane", "cylinder"]
    );
    // Area 4 at centroid radius 8.5; the walls at radii 9.5 and 7.5 (2 wide) and the two
    // annular sectors from 7.5 to 9.5.
    let sector = 0.5 * (9.5 * 9.5 - 7.5 * 7.5) * FRAC_PI_2;
    assert_mass(
        &b,
        [
            4.0 * 8.5 * FRAC_PI_2,
            2.0 * (9.5 + 7.5) * FRAC_PI_2 + 2.0 * sector + 8.0,
        ],
        "box bend",
    );
}

#[test]
fn arc_walls_by_kind() {
    // Across the axis a plane, a slanted line a cone, an arc a ring torus, a line at one
    // radius a cylinder. (A sphere needs a profile arc centred on the axis, which the
    // profile then reaches: refused as a tight arc.)
    let profile = vec![
        ln([-1.0, -1.0], [1.0, -1.0]),
        ln([1.0, -1.0], [2.0, 1.0]),
        arc([0.5, 1.0], [2.0, 1.0], [-1.0, 1.0], true),
        ln([-1.0, 1.0], [-1.0, -1.0]),
    ];
    let pieces = bent(0.0, 10.0, 0.0);
    let (b, f) = make(&[profile], &pieces[1..]);
    assert_closed(&b, 2, 2);
    assert_eq!(
        kinds(&b, &f.walls[0][0]),
        ["plane", "cone", "torus", "cylinder"]
    );
    // Pappus about the axis: the profile's area and its centroid's distance from the axis
    // (the profile's x axis points at it, so distance 10 - x).
    let tri = [(-1.0, -1.0), (1.0, -1.0), (2.0, 1.0), (-1.0, 1.0)];
    let mut a = 0.0;
    let mut mx = 0.0;
    for i in 0..4 {
        let (x0, y0) = tri[i];
        let (x1, y1) = tri[(i + 1) % 4];
        let c = x0 * y1 - x1 * y0;
        a += 0.5 * c;
        mx += (x0 + x1) * c / 6.0;
    }
    // The half disc of radius 1.5 above y = 1 centred at x = 0.5.
    let half = 0.5 * PI * 1.5 * 1.5;
    a += half;
    mx += half * 0.5;
    let xbar = mx / a;
    let m = measure(&b);
    assert_within(
        m.volume,
        m.error.volume,
        a * (10.0 - xbar) * FRAC_PI_2,
        "volume",
    );
}

#[test]
fn bent_rod_is_line_arc_line() {
    let length = 10.0 + 10.0 * FRAC_PI_2 + 5.0;
    let (b, f) = make(
        &[vec![circle([0.0, 0.0], 2.0, true)]],
        &bent(10.0, 10.0, 5.0),
    );
    assert_closed(&b, 2, 2);
    assert_eq!(f.walls.len(), 3);
    assert_eq!(b.faces().len(), 5);
    assert_eq!(kinds(&b, &f.walls[1][0]), ["torus"]);
    assert_mass(&b, tube(4.0 * PI, 4.0 * PI, length, true), "bent rod");
    // Smooth joints: no ellipse anywhere.
    assert!(ellipses(&b).is_empty());
}

#[test]
fn five_segment_profile_counts() {
    let profile = vec![
        ln([-2.0, -1.0], [2.0, -1.0]),
        ln([2.0, -1.0], [2.0, 1.0]),
        arc([1.0, 1.0], [2.0, 1.0], [0.0, 1.0], true),
        ln([0.0, 1.0], [-2.0, 1.0]),
        ln([-2.0, 1.0], [-2.0, -1.0]),
    ];
    let (b, f) = make(&[profile], &bent(10.0, 10.0, 0.0));
    // 5 walls a piece and two caps; 3 sections of 5 rims and 2 x 5 rails; 3 x 5 vertices.
    assert_eq!(
        (b.faces().len(), b.edges().len(), b.vertices().len()),
        (12, 25, 15)
    );
    assert_eq!(
        kinds(&b, &f.walls[0][0]),
        ["plane", "plane", "cylinder", "plane", "plane"]
    );
    assert_eq!(
        kinds(&b, &f.walls[1][0]),
        ["plane", "cylinder", "torus", "plane", "cylinder"]
    );
    assert_closed(&b, 2, 2);
    let a = 8.0 + 0.5 * PI;
    let m = measure(&b);
    // The half disc's centroid is at x = 1, so the profile's x-moment is pi/2 (the box's is
    // zero) and the arc piece's volume Pappus's about radius 10 - xbar.
    let xbar = 0.5 * PI / a;
    let want = a * 10.0 + a * (10.0 - xbar) * FRAC_PI_2;
    assert_within(m.volume, m.error.volume, want, "volume");
}

#[test]
fn square_l_mitre() {
    for turn in [FRAC_PI_2, PI / 3.0, 2.0 * PI / 3.0] {
        let (s, c) = fmath::sin_cos(turn);
        let corner = p3(0.0, 0.0, 10.0);
        let pieces = polyline(&[Point3::ORIGIN, corner, corner + Vec3::new(s, 0.0, c) * 8.0]);
        let (b, f) = make(&[square(2.0)], &pieces);
        assert_closed(&b, 2, 2);
        assert_eq!(b.faces().len(), 10);
        assert_eq!(f.walls.len(), 2);
        assert_mass(&b, tube(4.0, 8.0, 18.0, true), &format!("L at {turn}"));
        // The mitre section is 2 by 2 / cos(turn / 2) about the corner.
        let far = fmath::hypot(1.0, 1.0 / fmath::cos(0.5 * turn));
        let mitre: Vec<f64> = b
            .vertices()
            .map(|v| (v.point() - corner).length())
            .filter(|&d| d < 3.0)
            .collect();
        assert_eq!(mitre.len(), 4);
        for d in mitre {
            assert!((d - far).abs() < 1e-12, "{d} {far}");
        }
    }
}

#[test]
fn circle_l_mitre_is_an_ellipse() {
    let corner = p3(0.0, 0.0, 10.0);
    let pieces = polyline(&[Point3::ORIGIN, corner, p3(10.0, 0.0, 10.0)]);
    let (b, f) = make(&[vec![circle([0.0, 0.0], 1.5, true)]], &pieces);
    assert_closed(&b, 2, 2);
    assert_eq!(kinds(&b, &f.walls[0][0]), ["cylinder"]);
    assert_eq!(kinds(&b, &f.walls[1][0]), ["cylinder"]);
    let e = ellipses(&b);
    assert_eq!(e.len(), 1);
    assert!((e[0][0] - 1.5 * 2.0_f64.sqrt()).abs() < 1e-12, "{e:?}");
    assert!((e[0][1] - 1.5).abs() < 1e-12, "{e:?}");
    assert_mass(&b, tube(2.25 * PI, 3.0 * PI, 20.0, true), "circle L");
}

#[test]
fn polyline_tube_out_of_plane() {
    let pieces = polyline(&[
        Point3::ORIGIN,
        p3(0.0, 0.0, 10.0),
        p3(10.0, 0.0, 10.0),
        p3(10.0, 10.0, 10.0),
        p3(10.0, 10.0, 25.0),
    ]);
    let (b, f) = make(&[vec![circle([0.0, 0.0], 1.0, true)]], &pieces);
    assert_closed(&b, 2, 2);
    assert_eq!(f.walls.len(), 4);
    assert_eq!(ellipses(&b).len(), 3);
    assert_mass(&b, tube(PI, TAU, 45.0, true), "tube");

    // A square, so that the frame's turn shows in the plane walls.
    let (b, _) = make(&[square(1.0)], &pieces);
    assert_closed(&b, 2, 2);
    assert_mass(&b, tube(1.0, 4.0, 45.0, true), "square tube");
}

#[test]
fn bend_then_corner() {
    let mut pieces = bent(10.0, 10.0, 6.0);
    pieces.push(line(p3(16.0, 0.0, 20.0), p3(16.0, 7.0, 20.0)));
    let (b, f) = make(&[vec![circle([0.0, 0.0], 1.0, true)]], &pieces);
    assert_closed(&b, 2, 2);
    assert_eq!(f.walls.len(), 4);
    assert_eq!(ellipses(&b).len(), 1);
    let length = 10.0 + 10.0 * FRAC_PI_2 + 6.0 + 7.0;
    assert_mass(&b, tube(PI, TAU, length, true), "bend then corner");
}

#[test]
fn hole_lines_the_tube() {
    let loops = [square(4.0), vec![circle([0.0, 0.0], 1.0, true)]];
    let pieces = bent(10.0, 10.0, 5.0);
    let (b, f) = make(&loops, &pieces);
    // A thick pipe: genus one.
    assert_closed(&b, 0, 2);
    assert_eq!(f.walls[0].len(), 2);
    assert_eq!(kinds(&b, &f.walls[0][1]), ["cylinder"]);
    assert_eq!(kinds(&b, &f.walls[1][1]), ["torus"]);
    let length = 10.0 + 10.0 * FRAC_PI_2 + 5.0;
    assert_mass(
        &b,
        tube(16.0 - PI, 16.0 + TAU, length, true),
        "square with a hole",
    );
}

#[test]
fn closed_square_frame() {
    let pieces = polyline(&[
        Point3::ORIGIN,
        p3(0.0, 0.0, 10.0),
        p3(10.0, 0.0, 10.0),
        p3(10.0, 0.0, 0.0),
        Point3::ORIGIN,
    ]);
    let (b, f) = make(&[square(2.0)], &pieces);
    assert!(f.start.is_empty() && f.end.is_empty());
    assert_eq!(b.faces().len(), 16);
    assert_closed(&b, 0, 2);
    assert_mass(&b, tube(4.0, 8.0, 40.0, false), "picture frame");

    // A circle in it: four ellipses, one at each corner.
    let (b, _) = make(&[vec![circle([0.0, 0.0], 1.0, true)]], &pieces);
    assert_closed(&b, 0, 2);
    assert_eq!(ellipses(&b).len(), 4);
    assert_mass(&b, tube(PI, TAU, 40.0, false), "round frame");
}

#[test]
fn closed_with_a_hole_has_a_hollow() {
    let pieces = polyline(&[
        Point3::ORIGIN,
        p3(0.0, 0.0, 10.0),
        p3(10.0, 0.0, 10.0),
        p3(10.0, 0.0, 0.0),
        Point3::ORIGIN,
    ]);
    let loops = [
        square(3.0),
        square(1.0)
            .into_iter()
            .rev()
            .map(|s| match s {
                Seg::Line { start, end } => ln(end, start),
                s @ Seg::Arc { .. } => s,
            })
            .collect(),
    ];
    let (b, _) = make(&loops, &pieces);
    // Two tori: the outer surface and the hole's, each a shell.
    assert_closed(&b, 0, 4);
    assert_mass(&b, tube(8.0, 16.0, 40.0, false), "hollow frame");
}

#[test]
fn whole_turn_is_a_torus() {
    let pieces = [Piece::Arc {
        centre: p3(10.0, 0.0, 0.0),
        axis: unit(0.0, 1.0, 0.0),
        start: Point3::ORIGIN,
        angle: TAU,
    }];
    let (b, f) = make(&[vec![circle([0.0, 0.0], 2.0, true)]], &pieces);
    assert!(f.start.is_empty());
    assert_eq!(kinds(&b, &f.walls[0][0]), ["torus"]);
    assert_closed(&b, 0, 2);
    assert_mass(&b, tube(4.0 * PI, 4.0 * PI, 10.0 * TAU, false), "torus");

    // A square: two cylinders and two annuli.
    let (b, f) = make(&[square(2.0)], &pieces);
    assert_eq!(
        kinds(&b, &f.walls[0][0]),
        ["plane", "cylinder", "plane", "cylinder"]
    );
    assert_closed(&b, 0, 2);
    assert_mass(&b, tube(4.0, 8.0, 10.0 * TAU, false), "square ring");
}

#[test]
fn deterministic() {
    let pieces = bent(10.0, 10.0, 5.0);
    let loops = [square(4.0), vec![circle([0.5, 0.0], 1.0, true)]];
    let (a, fa) = make(&loops, &pieces);
    let (b, fb) = make(&loops, &pieces);
    assert_eq!(fa, fb);
    let points = |b: &Brep| -> Vec<[u64; 3]> {
        b.vertices()
            .map(|v| v.point().to_array().map(f64::to_bits))
            .collect()
    };
    assert_eq!(points(&a), points(&b));
}

/// KC-1 (SolidCraft's `swept_run`): a 6 x 6 square up `+z` for 10, round a quarter bend of
/// radius 2 about `+y` and on along `+x` for 10 reaches 1 past the bend's axis. The bend is
/// swept as its two sides revolved apart: the side on the path's side a quarter disc of
/// radius 5, the side past the axis a quarter disc of radius 1 inside both legs. Everything
/// is the extrusion along `y` (6) of a region of the `xz` plane: the legs (60 each, sharing
/// a unit square) and the quarter disc, `6 (119 + 25 pi / 4)`. Each piece names its walls;
/// the far side lies inside the legs, so the bend's segment past the axis is buried and the
/// two the axis cuts keep their near faces.
#[test]
fn a_profile_past_a_bends_axis_sweeps_the_bend_by_sides() {
    let pieces = bent(10.0, 2.0, 10.0);
    let (b, faces) = make(&[square(6.0)], &pieces);
    assert_volume(&b, 6.0 * (119.0 + 6.25 * PI), "past the axis");
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
    assert_eq!(faces.walls.len(), 3);
    assert!(faces.start.len() == 1 && faces.end.len() == 1);
    let bend = faces.walls.get(1).and_then(|l| l.first()).unwrap();
    assert!(
        matches!(
            bend[..],
            [Wall::Face(_), Wall::Buried, Wall::Face(_), Wall::Face(_)]
        ),
        "{bend:?}"
    );
}

/// PF3238 (SolidCraft's `swept_run`, issue #12126): the bend of
/// [`a_profile_past_a_bends_axis_sweeps_the_bend_by_sides`] at an end of the path, or alone.
/// Alone, its two sides are the whole sweep: a quarter turn of the square about the axis, the
/// square's first moment about it `6 x (25 / 2 + 1 / 2) = 78` (Pappus, side by side), so
/// `39 pi`; both sides keep their faces, so the two segments the axis cuts are split and the
/// one past it is a face. The quarters meet only along the axis: two solids touching there,
/// the swept point set; each end's cap is both quarters' faces there, one in each solid
/// (PF3238 ruling: every cap face is named). With a stretch of 10 after it or before it, the side past the axis
/// lies inside that stretch as before: `6 (60 + 25 pi / 4)`. Each sweep has both its caps.
#[test]
fn a_profile_past_the_axis_of_a_bend_at_an_end_of_the_path_sweeps_by_sides() {
    let (b, faces) = make(&[square(6.0)], &bent(0.0, 2.0, 0.0)[1..]);
    assert_volume(&b, 39.0 * PI, "lone bend");
    assert_full(&b, "lone bend");
    // the two sides' quarters meet only along the axis: two solids (and the outside)
    assert_eq!(b.regions().len(), 3);
    assert_eq!(b.shells().len(), 3);
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
    // each end's cap: one face on each side of the axis, planes of the body, all distinct
    assert!(faces.start.len() == 2 && faces.end.len() == 2, "{faces:?}");
    let caps: Vec<FaceId> = faces.start.iter().chain(&faces.end).copied().collect();
    for (k, &f) in caps.iter().enumerate() {
        assert!(matches!(b.face(f).unwrap().surface(), Surface::Plane(_)));
        assert!(!caps[..k].contains(&f));
    }
    let walls = faces.walls.first().and_then(|l| l.first()).unwrap();
    assert!(
        matches!(
            walls[..],
            [
                Wall::Split { .. },
                Wall::Face(_),
                Wall::Split { .. },
                Wall::Face(_)
            ]
        ),
        "{walls:?}"
    );
    let first = &bent(0.0, 2.0, 10.0)[1..];
    let last = bent(10.0, 2.0, 0.0);
    for (pieces, at, what) in [
        (first, 0, "bend then stretch"),
        (&last[..], 1, "stretch then bend"),
    ] {
        let (b, faces) = make(&[square(6.0)], pieces);
        assert_volume(&b, 6.0 * (60.0 + 6.25 * PI), what);
        assert_full(&b, what);
        let bad = violations(&b.edit(), Tolerance::default());
        assert!(bad.is_empty(), "{what}: {bad:?}");
        assert!(faces.start.len() == 1 && faces.end.len() == 1, "{what}");
        let bend = faces.walls.get(at).and_then(|l| l.first()).unwrap();
        assert!(
            matches!(
                bend[..],
                [Wall::Face(_), Wall::Buried, Wall::Face(_), Wall::Face(_)]
            ),
            "{what}: {bend:?}"
        );
    }
}

/// PF3254 (SolidCraft's `swept_run`): two bends in a row that the 6 x 6 square reaches past
/// (radius 2, 1 past each axis) are swept by their sides, each side of each bend revolved
/// apart and joined in SolidCraft's order. The square is the extrusion along `y` (6) of a
/// segment of the `xz` plane, so each volume is 6 times an area there:
/// - a half turn as two quarters about one axis is one half turn (the two turn as one): the
///   near sides a half disc of radius 5, the far sides a half disc of radius 1,
///   `6 pi (25 + 1) / 2 = 78 pi`;
/// - after a stretch of 10 the far half disc lies inside the stretch: `6 (60 + 25 pi / 2)`;
/// - an S, the second quarter turning back about an axis 4 on: the near quarter discs of
///   radius 5 meet only along the line between the centres, and each far quarter disc of
///   radius 1 lies inside the other bend's near quarter (`a^2 + (4 + b)^2 <= 25` wherever
///   `a^2 + b^2 <= 1`, `b >= 0`): `6 x 2 x 25 pi / 4 = 75 pi`.
///
/// Each is clean, with both caps named; the bends' walls are named on each piece. A U, a
/// stretch of 10 on each side of the half turn, overlaps itself: the second stretch buries a
/// wall of the first whole, which no face can name, so it is refused by name (an open path's
/// unions are strict, sweep-review-4 (b)).
#[test]
fn two_bends_in_a_row_a_profile_reaches_past_sweep_by_sides() {
    let quarter = |centre: Point3, axis: UnitVec3, start: Point3| Piece::Arc {
        centre,
        axis,
        start,
        angle: FRAC_PI_2,
    };
    let y = unit(0.0, 1.0, 0.0);
    // up +z from the origin, round (2, 0, 0) to (2, 0, 2) heading +x
    let first = quarter(p3(2.0, 0.0, 0.0), y, Point3::ORIGIN);
    let half = [first, quarter(p3(2.0, 0.0, 0.0), y, p3(2.0, 0.0, 2.0))];
    let one = [Piece::Arc {
        centre: p3(2.0, 0.0, 0.0),
        axis: y,
        start: Point3::ORIGIN,
        angle: PI,
    }];
    let (whole, _) = make(&[square(6.0)], &one);
    assert_volume(&whole, 78.0 * PI, "one half turn");
    let up = |d: f64| Vec3::new(0.0, 0.0, d);
    let shift = |q: Piece, d: f64| match q {
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } => Piece::Arc {
            centre: centre + up(d),
            axis,
            start: start + up(d),
            angle,
        },
        q => q,
    };
    let after = [
        line(Point3::ORIGIN, p3(0.0, 0.0, 10.0)),
        shift(half[0], 10.0),
        shift(half[1], 10.0),
    ];
    let s_bend = [
        first,
        quarter(p3(2.0, 0.0, 4.0), unit(0.0, -1.0, 0.0), p3(2.0, 0.0, 2.0)),
    ];
    for (pieces, want, bends, what) in [
        (&half[..], 78.0 * PI, [0, 1], "two quarters"),
        (
            &after[..],
            6.0 * (60.0 + 12.5 * PI),
            [1, 2],
            "stretch, two quarters",
        ),
        (&s_bend[..], 75.0 * PI, [0, 1], "S"),
    ] {
        let (b, faces) = make(&[square(6.0)], pieces);
        assert_volume(&b, want, what);
        assert_full(&b, what);
        let bad = violations(&b.edit(), Tolerance::default());
        assert!(bad.is_empty(), "{what}: {bad:?}");
        assert!(!faces.start.is_empty() && !faces.end.is_empty(), "{what}");
        assert_eq!(faces.walls.len(), pieces.len(), "{what}");
        for k in bends {
            let walls = faces.walls.get(k).and_then(|l| l.first()).unwrap();
            assert_eq!(walls.len(), 4, "{what}: {walls:?}");
        }
    }
    let mut u = after.to_vec();
    u.push(line(p3(4.0, 0.0, 10.0), p3(4.0, 0.0, 0.0)));
    let e = refusal(&[square(6.0)], &plain(), &u);
    assert!(
        matches!(
            e,
            MakeError::Unsupported(Unsupported::CornerWallLost { piece: 0 })
        ),
        "{e:?}"
    );
}

#[test]
fn refuses_a_tight_arc() {
    let pieces = bent(0.0, 2.0, 0.0);
    // A circle crossing the axis; one that only touches it is a horn (sweep_horn.rs). Round
    // one bend it sweeps by sides (PF3238): a quarter turn of its first moment about the axis,
    // 1.5 from its centre, `4 pi x 1.5` plus twice the moment of the segment past the axis,
    // `int (u - 1.5) 2 sqrt(4 - u^2) du` over `[1.5, 2]`.
    let (d, r): (f64, f64) = (1.5, 2.0);
    let h = (r * r - d * d).sqrt();
    let segment = r * r * fmath::acos(d / r) - d * h;
    let past = 2.0 / 3.0 * h * h * h - d * segment;
    let (b, _) = make(&[vec![circle([0.5, 0.0], 2.0, true)]], &pieces[1..]);
    assert_volume(
        &b,
        FRAC_PI_2 * (PI * r * r * d + 2.0 * past),
        "circle by sides",
    );
    assert_full(&b, "circle by sides");
    // Two such bends one after the other sweep by sides too (PF3254): a half turn, twice
    // the quarter's moment.
    let half = [
        pieces[1],
        Piece::Arc {
            centre: p3(2.0, 0.0, 0.0),
            axis: unit(0.0, 1.0, 0.0),
            start: p3(2.0, 0.0, 2.0),
            angle: FRAC_PI_2,
        },
    ];
    let (b, _) = make(&[vec![circle([0.5, 0.0], 2.0, true)]], &half);
    assert_volume(
        &b,
        PI * (PI * r * r * d + 2.0 * past),
        "circle round two bends",
    );
    assert_full(&b, "circle round two bends");
    // A corner beside the bend is not swept by sides: refused at the bend.
    let cornered = [pieces[1], line(p3(2.0, 0.0, 2.0), p3(2.0, 0.0, 12.0))];
    let e = refusal(&[vec![circle([0.5, 0.0], 2.0, true)]], &plain(), &cornered);
    assert!(
        matches!(e, MakeError::Refused(Refusal::TightArc { piece: 0, .. })),
        "{e:?}"
    );
    // The reach is towards the axis: the same circle moved away from it fits.
    let ok = sweep(
        &region(&[vec![circle([-1.0, 0.0], 2.0, true)]]),
        &plain(),
        &path(&pieces[1..]),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    );
    assert!(ok.is_ok(), "{ok:?}");
}

#[test]
fn mitres_that_meet_unite_the_runs() {
    // A U: the middle piece's mitres lean towards each other, 1 each for a 2-wide square.
    // At 1.5 wide they meet inside the section: the runs are cut at the corners and united
    // (PF3073, SolidCraft's `cornered`), the U's legs overlapping into the 3.5 x 11 block 2
    // deep.
    let u = |w: f64| {
        polyline(&[
            Point3::ORIGIN,
            p3(0.0, 0.0, 10.0),
            p3(w, 0.0, 10.0),
            p3(w, 0.0, 0.0),
        ])
    };
    let (b, faces) = make(&[square(2.0)], &u(1.5));
    assert_full(&b, "U 1.5");
    assert_volume(&b, 3.5 * 11.0 * 2.0, "U 1.5");
    assert_eq!(faces.walls.len(), 3, "U 1.5");
    let (b, _) = make(&[square(2.0)], &u(2.5));
    assert_closed(&b, 2, 2);
    assert_mass(&b, tube(4.0, 8.0, 22.5, true), "U");

    // A zig: the same piece between parallel mitres is a parallelogram, however short.
    let zig = polyline(&[
        Point3::ORIGIN,
        p3(0.0, 0.0, 10.0),
        p3(1.5, 0.0, 10.0),
        p3(1.5, 0.0, 20.0),
    ]);
    let (b, _) = make(&[square(2.0)], &zig);
    assert_closed(&b, 2, 2);
    assert_mass(&b, tube(4.0, 8.0, 21.5, true), "zig");
}

/// A misplaced plain profile along a line: off the start in a plane through it, moved in
/// its plane to the start, the unit square's prism `10`; tilted at the start, carried from
/// where it lies (PF1046, the pin's `sweep_along_segments`): tilted, every
/// plane `z = c` holds its shadow, `cos(tilt) * 10` (to the walls' nets, 1e-7). One whose plane holds the path's tangent
/// would sweep in its own plane into nothing; the pin refuses it since #23661, here as a
/// crossing law.
#[test]
fn a_misplaced_profile_is_carried_or_refused_edge_on() {
    let pieces = polyline(&[Point3::ORIGIN, p3(0.0, 0.0, 10.0)]);
    let off = Frame::new(
        p3(0.5, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let carried = |frame: &Frame| {
        let m = sweep(
            &region(&[square(1.0)]),
            frame,
            &path(&pieces),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        assert_closed(&m.body, 2, 2);
        measure(&m.body).volume
    };
    let near = |got: f64, want: f64| assert!((got - want).abs() <= 1e-7 * want, "{got} {want}");
    near(carried(&off), 10.0);
    let tilted = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.1, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    near(carried(&tilted), 10.0 / 1.01_f64.sqrt());
    let edge_on = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let e = refusal(&[square(1.0)], &edge_on, &pieces);
    assert!(
        matches!(
            e,
            MakeError::Refused(Refusal::Law(LawFault::Crossing { .. }))
        ),
        "{e:?}"
    );
}

/// `integral_0^y sqrt(r^2 - t^2) dt`: the area under a circle of radius `r` about the
/// origin over `[0, y]`.
fn under_circle(r: f64, y: f64) -> f64 {
    0.5 * y * (r * r - y * y).sqrt() + 0.5 * r * r * fmath::asin(y / r)
}

/// The part of an annulus strip of radius `r` about a centre 10 from a corner that lies
/// behind the corner's 45 degree mitre and goes with the arc run's cut (PF3469, the mitre):
/// the strip's points within `y` of the corner's ray between the circle of radius `r` and
/// the mitre line `x = 10 - y` (inner, `r < 10`), or between the line `x = 10 + y` and the
/// circle (outer, `r > 10`), up to where they meet ([`under_circle`]).
fn mitre_bite(r: f64, outer: bool) -> f64 {
    let d = (400.0 - 8.0 * (100.0 - r * r)).sqrt();
    if outer {
        let s = (d - 20.0) / 4.0;
        under_circle(r, s) - 10.0 * s - 0.5 * s * s
    } else {
        let y = (20.0 - d) / 4.0;
        10.0 * y - 0.5 * y * y - under_circle(r, y)
    }
}

/// KC-3 (SolidCraft's `cornered`): a 1 x 1 square up `+z` for 10, then a quarter turn of
/// radius 10 about `+y` heading `-x` at a corner. Everything is the extrusion along `y`
/// of a region of the `xz` plane, mitred (PF3469): the arm cut back to the mitre
/// `z - x = 10` (area 10, the mitre's wedges trade), the quarter annulus (5 pi) less the bit
/// of its outer half behind the mitre (all inside the arm, [`mitre_bite`]), plus the arc
/// run's lead triangle past the mitre (1/8). That is 6.8e-5 of the whole
/// short: the runs meet on the parabola inside the corner, 25.709948 (PF11426).
#[test]
fn a_corner_on_an_arc_is_cut_where_its_runs_meet() {
    let pieces = [
        line(Point3::ORIGIN, p3(0.0, 0.0, 10.0)),
        Piece::Arc {
            centre: p3(0.0, 0.0, 20.0),
            axis: unit(0.0, 1.0, 0.0),
            start: p3(0.0, 0.0, 10.0),
            angle: FRAC_PI_2,
        },
    ];
    let made = sweep(
        &region(&[square(1.0)]),
        &plain(),
        &path(&pieces),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    );
    let want = 10.0 + 5.0 * PI + 0.125 - mitre_bite(10.5, true);
    let m = whole_at_the_corner(made, want, 25.709_948, "corner on an arc");
    assert_eq!(m.body.shells().len(), 2);
    assert_eq!(m.faces.walls.len(), 2);
    assert!(m.faces.start.len() == 1 && m.faces.end.len() == 1);
}

/// SolidCraft's `non_coplanar_arc_corner_trims_cleanly_along_corner_axis`: up `+y` to the
/// origin, then a quarter turn of radius 10 down into `-z` (heading `+x`), an 8 x 0.2 bar
/// across the corner's plane, mitred on `x + y = 0` (PF3469, PF3722): the arm cut back to the
/// mitre (`1.6 * 20`, its wedges trade), the arc run's lead triangle past the mitre on the
/// corner's outer side (`0.2 * 8`) and the arc's run (`1.6 * 5 pi`) less its sweep behind the
/// mitre, `R = integral_0^4 (4 - x) (sqrt(10.1^2 - x^2) - sqrt(9.9^2 - x^2)) dx` (the run's
/// strip `y` in `[-4, 0]` at `x < -y`, its section `x` across the annulus about `y`). The
/// arc bends out of the corner's plane, so `R` (1.6224) is not the triangle's 1.6: the
/// volume is 57.110301, not SolidCraft's area times length `1.6 (20 + 5 pi)` (57.1327, its
/// test's bound 1e-3); the pin builds 57.110301145 too. Nothing is left on the arm's side
/// of the mitre below its floor.
#[test]
fn a_corner_on_an_arc_bending_along_the_corner_axis_is_mitred() {
    let pieces = [
        line(p3(0.0, -20.0, 0.0), Point3::ORIGIN),
        Piece::Arc {
            centre: p3(0.0, 0.0, -10.0),
            axis: unit(0.0, 1.0, 0.0),
            start: Point3::ORIGIN,
            angle: FRAC_PI_2,
        },
    ];
    let frame = Frame::new(
        p3(0.0, -20.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let m = sweep(
        &region(&[polygon(&[
            [-4.0, -0.1],
            [4.0, -0.1],
            [4.0, 0.1],
            [-4.0, 0.1],
        ])]),
        &frame,
        &path(&pieces),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    // integral_0^4 (4 - x) sqrt(r^2 - x^2) dx
    let behind = |r: f64| {
        let q = r * r - 16.0;
        4.0 * under_circle(r, 4.0) + (q * q.sqrt() - r * r * r) / 3.0
    };
    let want = 32.0 + 1.6 + 8.0 * PI - (behind(10.1) - behind(9.9));
    assert_volume(&m.body, want, "arc bending along the corner's axis");
    crate::sweep_corner_beside_arc::assert_cut_flat(&path(&pieces), &m.faces.warnings);
    // SolidCraft's own check: within 1e-3 of the area times the length
    let solidcraft = 1.6 * (20.0 + 5.0 * PI);
    assert!((want - solidcraft).abs() <= 1e-3 * solidcraft);
    let bad = violations(&m.body.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
    for v in m.body.vertices() {
        let q = v.point();
        if q.x + q.y < -0.05 {
            assert!(q.z >= -0.1 - 1e-9, "a vertex past the entry mitre at {q:?}");
        }
    }
}

/// A closed "D": 20 along `+x`, then half a turn of radius 10 about `+z` back to the start,
/// a corner at each end of the arc (the closing corner one of them). A 1 x 1 square, mitred
/// (PF3469): the bar cut back to both mitres (area 20), the half annulus (10 pi) less the bit
/// of its inner half behind each mitre ([`mitre_bite`]), plus each arc lead's triangle past
/// its mitre (1/8), all 1 high. That is 1.8e-4 short of the body whose runs meet on the
/// parabolas inside the corners, 51.411539, which is what is built (PF11426).
#[test]
fn a_closed_path_closing_on_an_arc_corner_is_cut_where_its_runs_meet() {
    let pieces = [
        line(p3(-10.0, 0.0, 0.0), p3(10.0, 0.0, 0.0)),
        Piece::Arc {
            centre: Point3::ORIGIN,
            axis: unit(0.0, 0.0, 1.0),
            start: p3(10.0, 0.0, 0.0),
            angle: PI,
        },
    ];
    let frame = Frame::new(
        p3(-10.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let made = sweep(
        &region(&[square(1.0)]),
        &frame,
        &path(&pieces),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    );
    let want = 20.0 + 10.0 * PI + 2.0 * (0.125 - mitre_bite(9.5, false));
    let m = whole_at_the_corner(made, want, 51.411_539, "closed D");
    assert!(m.faces.start.is_empty() && m.faces.end.is_empty());
}

/// PF3572, PF3469: a circular segment, an arc of radius 3 about `+z` through `phi` closed by
/// its chord, a corner at each end of the chord, the bar `[-w, w]` 1 high swept round it and
/// mitred at each corner (PF3469: the mitre-trimmed body, as the pin builds it). In the plane
/// the body is the segment grown by `w` with mitred corners less its hole: grown, its area
/// `A = R^2 (phi - sin phi) / 2`, the band `w P` outside its boundary of length
/// `P = R phi + 2 R sin tau` (`tau` half the chord's turn, `(2 pi - phi) / 2`) and the caps
/// round the arc's ends and the corners' wedges `w^2 (phi / 2 + 2 tan(tau / 2))`; the hole
/// is bounded by the chord moved in by `w`, each corner's mitre line from where it meets
/// that line (`w / sin` of half the corner's inner angle along it) to where it first meets the
/// circle of radius `R - w`, and that circle round between them ([`segment_mitre_hole`]):
/// each arc run's sweep is cut by its mitre next to its corner only. The pin builds the same
/// (37.412621 for `w = 1` at 300 degrees, 74.770175 for `w = 2`, 35.487449 at 240 degrees). All
/// three are short of the body whose runs meet on the parabolas inside the corners (`right`), so
/// they are cut there instead (PF11426).
/// At `w = 2.5` (300 degrees) the mitre lines miss the circle of radius `R - w`, so the plane does
/// not say how far it cuts the arc run, which turns back round its axis (the corners were
/// united and named, PF3722). The parabolas do, and nothing is left to name: the segment grown by `w` less the segment shrunk
/// by `w`, the disc of radius `R - w` less its part past the chord moved in by `w`
/// (93.450651; the pin's box also takes the arc's sweep by its far end, 92.483867).
#[test]
fn a_circular_segment_is_cut_where_its_runs_meet() {
    for (deg, w, pin, right) in [
        (300.0, 1.0, 37.412_621, 37.413_171),
        (300.0, 2.0, 74.770_175, 74.799_338),
        (240.0, 1.0, 35.487_449, 35.496_137),
        (300.0, 2.5, 92.483_867, 93.450_651),
    ] {
        let (radius, phi): (f64, f64) = (3.0, f64::to_radians(deg));
        let tau = (2.0 * PI - phi) / 2.0;
        let start = p3(radius, 0.0, 0.0);
        let end = p3(radius * fmath::cos(phi), radius * fmath::sin(phi), 0.0);
        let pieces = [
            Piece::Arc {
                centre: Point3::ORIGIN,
                axis: unit(0.0, 0.0, 1.0),
                start,
                angle: phi,
            },
            line(end, start),
        ];
        let frame = Frame::new(start, Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        let bar = polygon(&[[0.0, -w], [1.0, -w], [1.0, w], [0.0, w]]);
        let made = sweep(
            &region(&[bar]),
            &frame,
            &path(&pieces),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        );
        let area = radius * radius * (phi - fmath::sin(phi)) / 2.0;
        let length = radius * phi + 2.0 * radius * fmath::sin(tau);
        let caps = w * w * (phi / 2.0 + 2.0 * fmath::tan(tau / 2.0));
        let grown = area + w * length + caps;
        if let Some(hole) = segment_mitre_hole(radius, phi, w) {
            let want = grown - hole;
            whole_at_the_corner(made, want, right, "circular segment");
            assert!((want - pin).abs() < 1e-6, "the pin's {pin} vs {want}");
        } else {
            let m = made.unwrap();
            let (r, d) = (radius - w, radius * fmath::cos(tau) - w);
            let hole = r * r * fmath::acos(d / r) - d * (r * r - d * d).sqrt();
            let want = grown - (PI * r * r - hole);
            assert_volume(&m.body, want, "circular segment, a wide bar");
            assert!(want - pin > 0.9, "the pin's {pin} vs {want}");
            assert!((want - right).abs() < 1e-6, "{want}");
            let unmitred = m
                .faces
                .warnings
                .iter()
                .filter(|x| matches!(x.kind, WarningKind::CornerNotMitred { .. }))
                .count();
            assert_eq!(unmitred, 0);
            let bad = violations(&m.body.edit(), Tolerance::default());
            assert!(bad.is_empty(), "{bad:?}");
        }
    }
}

/// The hole of [`a_circular_segment_is_cut_where_its_runs_meet`]'s mitred body in the plane
/// (Green's theorem over its boundary): `None` where a corner's mitre line misses the circle
/// of radius `R - w` or meets it before the chord moved in by `w`.
fn segment_mitre_hole(radius: f64, phi: f64, w: f64) -> Option<f64> {
    let r = radius - w;
    let s = [radius, 0.0];
    let e = [radius * fmath::cos(phi), radius * fmath::sin(phi)];
    let unit = |v: [f64; 2]| {
        let l = fmath::hypot(v[0], v[1]);
        [v[0] / l, v[1] / l]
    };
    // each corner's inner bisector: the chord towards the other end and the arc back from it
    let corner = |at: [f64; 2], other: [f64; 2], tangent: [f64; 2]| {
        let c = unit([other[0] - at[0], other[1] - at[1]]);
        let b = unit([c[0] + tangent[0], c[1] + tangent[1]]);
        let half = 0.5 * fmath::acos(c[0] * tangent[0] + c[1] * tangent[1]);
        let on_chord = w / fmath::sin(half);
        // the first meeting with the circle along the bisector
        let bb = 2.0 * (at[0] * b[0] + at[1] * b[1]);
        let cc = at[0] * at[0] + at[1] * at[1] - r * r;
        let disc = bb * bb - 4.0 * cc;
        if disc <= 0.0 {
            return None;
        }
        let on_circle = (-bb - disc.sqrt()) / 2.0;
        (on_circle > on_chord).then(|| {
            let at_s = |t: f64| [at[0] + b[0] * t, at[1] + b[1] * t];
            (at_s(on_chord), at_s(on_circle))
        })
    };
    let (ps, qs) = corner(s, e, [0.0, 1.0])?;
    let (pe, qe) = corner(e, s, [fmath::sin(phi), -fmath::cos(phi)])?;
    let turn = (fmath::atan2(qe[1], qe[0]) - fmath::atan2(qs[1], qs[0])).rem_euclid(TAU);
    let mut hole = r * r * turn / 2.0;
    for (p, q) in [(qe, pe), (pe, ps), (ps, qs)] {
        hole += (p[0] * q[1] - p[1] * q[0]) / 2.0;
    }
    Some(hole)
}

/// sweep-review-1 (PF3722): the 60 degree sector of radius 5 (a radius out along `+x`, the arc
/// about `+z`, the radius back) under a bar reaching `w` in and `o` out, 1 high, mitred at its
/// three corners. Each run's mitre cut trims its own piece's sweep only, kept to that piece's
/// side of the joint where the run goes on: at the arc's ends the box's face on the mitre
/// plane of the run of the two radii reaches past the apex's mitre into the other radius's
/// sweep, and cutting there lost a part of the body, Full clean (27.803963 and 141.932369;
/// main refused the first `CornerWallLost` and built the second as the swept points' union,
/// 142.101364). The pieces' trimmed sweeps meet only on their mitre lines, which give the
/// body: the sector of radius `5 + o` (its points short of an arc end's mitre the radius's
/// band, past it the arc's annulus); less, where the bar reaches in short of the meeting of the
/// apex's mitre with an arc end's, `z = 5 / (1 + sqrt 3)` in from the radius, the triangle
/// between those two mitres past the bar's inner wall on each side (a hole through the body,
/// `(1 + sqrt 3)(z - w)^2 / 2` each); plus each radius's band outside the sector, `5 o`, with
/// the corner pieces past its two ends, the square `o^2` at the arc's end and `o^2 sqrt 3 / 2`
/// at the apex. The pin builds the same (28.002375, 141.979629). The first is right. The second is
/// 0.12 short of the body whose runs meet on the parabolas at the arc's ends, 142.101369, and is
/// cut there instead (PF11426).
#[test]
fn a_sector_is_mitred_where_its_arc_ends_mitres_reach_across_the_apex() {
    let (radius, phi) = (5.0_f64, PI / 3.0);
    let tip = p3(radius * fmath::cos(phi), radius * fmath::sin(phi), 0.0);
    let pieces = [
        line(Point3::ORIGIN, p3(radius, 0.0, 0.0)),
        Piece::Arc {
            centre: Point3::ORIGIN,
            axis: unit(0.0, 0.0, 1.0),
            start: p3(radius, 0.0, 0.0),
            angle: phi,
        },
        line(tip, Point3::ORIGIN),
    ];
    // the section's `y` is `-y`: in, towards the arc's axis, is `-y`
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let root3 = 3.0_f64.sqrt();
    let meet = radius / (1.0 + root3);
    for (w, o, pin) in [(2.0, 0.8, 28.002_375), (1.6, 4.0, 141.979_629)] {
        let bar = polygon(&[[0.0, -w], [1.0, -w], [1.0, o], [0.0, o]]);
        let made = sweep(
            &region(&[bar]),
            &frame,
            &path(&pieces),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        );
        let short = (meet - w).max(0.0);
        let want = (radius + o) * (radius + o) * phi / 2.0 - (1.0 + root3) * short * short
            + 2.0 * (radius * o + o * o + o * o * root3 / 2.0);
        assert!((want - pin).abs() < 1e-6, "the pin's {pin} vs {want}");
        if short > 0.0 {
            whole_at_the_corner(made, want, 142.101_369, "sector");
            continue;
        }
        let m = made.unwrap();
        assert_volume(&m.body, want, "sector");
        let bad = violations(&m.body.edit(), Tolerance::default());
        assert!(bad.is_empty(), "{bad:?}");
        // nothing is said of the body but where a step was sampled
        let said = m.faces.warnings.iter();
        let other: Vec<_> = said
            .filter(|w| !matches!(w.kind, WarningKind::Sampled { .. }))
            .collect();
        assert!(other.is_empty(), "{other:?}");
    }
}

/// PF3571 (seg-review-1 FIX 1): the circular segment (radius 3) with the bar `[-w, w]` 1 high
/// where each lead itself, not only its cutter, reaches back past the plane through the axis
/// and its arc's far end: 330 degrees at `w = 2.5` (half a unit off the axis, the chord's
/// wedge 30 degrees), 300 degrees at `w = 2.8` and 3. The run's sweep then holds those points
/// twice, its lead's and its arc's, so no cut by a tool can be made on it (it ended in the
/// Boolean's `Defect(Seeds)`; the pin builds these short). Cut where its runs meet the run is
/// whole (PF11426): the segment grown by `w` less the segment shrunk by it, as in
/// [`a_circular_segment_is_cut_where_its_runs_meet`]. A bar reaching the arc's axis, 3, is the swept
/// points and the corners' outer wedges: with `t` the tangent of 15 degrees, 300 degrees of the disc of
/// radius 6, `9 t` at either corner, and over the chord `1.5 + 3 t` to each side, `1.5 sqrt 3 + 3` from
/// the axis.
#[test]
fn a_bar_round_a_circular_segment_is_whole_where_its_lead_reaches_past_the_far_end() {
    let t = 2.0 - 3.0_f64.sqrt();
    let to_the_axis = 30.0 * PI + 18.0 * t + (1.5 * 3.0_f64.sqrt() + 3.0) * (1.5 + 3.0 * t);
    for (deg, w, right) in [
        (330.0, 2.5, 94.148_505_365_5),
        (300.0, 2.8, 104.567_871_71),
        (300.0, 3.0, to_the_axis),
    ] {
        let (radius, phi): (f64, f64) = (3.0, f64::to_radians(deg));
        let start = p3(radius, 0.0, 0.0);
        let end = p3(radius * fmath::cos(phi), radius * fmath::sin(phi), 0.0);
        let pieces = [
            Piece::Arc {
                centre: Point3::ORIGIN,
                axis: unit(0.0, 0.0, 1.0),
                start,
                angle: phi,
            },
            line(end, start),
        ];
        let frame = Frame::new(start, Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        let bar = polygon(&[[0.0, -w], [1.0, -w], [1.0, w], [0.0, w]]);
        let made = sweep(
            &region(&[bar]),
            &frame,
            &path(&pieces),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        assert_volume(&made.body, right, "circular segment");
        assert_full(&made.body, "circular segment");
    }
}

/// A path of an arc of radius `radius` about `+z` from `+x` through `phi`, with a line of `l`
/// before it, after it or both (`lines`), each at a corner of `turn`, and the frame of a bar drawn
/// from the path to the corners' outer side, along `x`: out from the arc's axis where the lines
/// turn `inwards`, else in towards it.
fn long_arc(
    (radius, phi): (f64, f64),
    (l, turn): (f64, f64),
    lines: [bool; 2],
    inwards: bool,
) -> (Vec<Piece>, Frame) {
    let way = if inwards { -1.0 } else { 1.0 };
    let (sin, cos) = fmath::sin_cos(turn);
    let radial = |t: f64| Vec3::new(fmath::cos(t), fmath::sin(t), 0.0);
    let on = |t: f64| Vec3::new(-fmath::sin(t), fmath::cos(t), 0.0);
    let at = |t: f64| Point3::ORIGIN + radial(t) * radius;
    // the line away from the arc at its end, and at its start back along the path
    let away = on(phi) * cos + radial(phi) * (way * sin);
    let back = on(0.0) * -cos + radial(0.0) * (way * sin);
    let mut pieces = Vec::new();
    if lines[0] {
        pieces.push(line(at(0.0) + back * l, at(0.0)));
    }
    pieces.push(Piece::Arc {
        centre: Point3::ORIGIN,
        axis: unit(0.0, 0.0, 1.0),
        start: at(0.0),
        angle: phi,
    });
    if lines[1] {
        pieces.push(line(at(phi), at(phi) + away * l));
    }
    let frame = if lines[0] {
        let side = on(0.0) * -sin - radial(0.0) * (way * cos);
        Frame::new(at(0.0) + back * l, back * -1.0, side)
    } else {
        Frame::new(at(0.0), on(0.0), radial(0.0) * -way)
    };
    (pieces, frame.unwrap())
}

/// What the bar 8 wide past the corner of [`a_bar_round_a_long_arc_is_cut_at_its_corners`] shares with the
/// start of the arc, `gap` round from the corner. Seen from the axis at an angle `t` from the corner,
/// the bar ends at `8 / sin t`. It begins at `22 / cos t`, the ring's near side being 22, or, where the
/// line turns in, before the ring does at 30. So the area is half the integral of
/// `min(far^2, 64 / sin^2 t) - near^2`, `near` the greater of the two beginnings.
fn shared_with_start(gap: f64, inwards: bool) -> f64 {
    let (w, far) = if inwards {
        (8.0_f64, 38.0_f64)
    } else {
        (8.0, 30.0)
    };
    // from where the bar ends within the ring, and to where it leaves it
    let switch = fmath::asin(w / far).max(gap);
    let to = if inwards {
        fmath::asin(w / 30.0)
    } else {
        fmath::atan(w / 22.0)
    };
    if to <= gap {
        return 0.0;
    }
    let near = if inwards {
        900.0 * (to - gap)
    } else {
        484.0 * (fmath::tan(to) - fmath::tan(gap))
    };
    let beyond =
        far * far * (switch - gap) + w * w * (1.0 / fmath::tan(switch) - 1.0 / fmath::tan(to));
    (beyond - near) / 2.0
}

/// A bar 8 wide and 2 high on the outer side of the corners between an arc of radius 30 and a line
/// square to it, before the arc, after it or both. The volume by hand, `w` the width: the arc's part of
/// the ring from 22 to 30 (from 30 to 38 where the lines turn in), `w l` for each line and `w^2`
/// for each corner, the square outside it. The lead past a corner is 8.8 long and seen from the arc's
/// axis under 21.8 degrees (16.4), so it passes the middle of the gap between the arc's ends from
/// 316 degrees on (327), and reaches the arc's other end from 338 (344): what it shares with the
/// arc there counts once ([`shared_with_start`]).
///
/// With a line at both ends of 335 degrees the two bars, each from 22 out and 8 wide, run through
/// each other in the gap, which counts once: what each has beyond the gap's middle, `h` round from it, is
/// the triangle with the legs `w - 22 tan h` and `w / tan h - 22`.
#[test]
fn a_bar_round_a_long_arc_is_cut_at_its_corners() {
    let (radius, w) = (30.0_f64, 8.0);
    let bar = polygon(&[[0.0, -1.0], [w, -1.0], [w, 1.0], [0.0, 1.0]]);
    for (inwards, l) in [(false, 20.0), (true, 8.0)] {
        for lines in [[false, true], [true, false], [true, true]] {
            for deg in [180.0, 250.0, 310.0, 335.0, 345.0, 355.0] {
                let both = lines == [true, true];
                // (past that a bar at both ends runs into the arc too, no plain shape)
                if deg > 340.0 && both {
                    continue;
                }
                let what = format!("{deg} degrees, lines {lines:?}, inwards {inwards}");
                let phi = f64::to_radians(deg);
                let (pieces, frame) = long_arc((radius, phi), (l, FRAC_PI_2), lines, inwards);
                let made = sweep(
                    &region(core::slice::from_ref(&bar)),
                    &frame,
                    &path(&pieces),
                    &PLAIN,
                    &mut PlainCx::new().cx(&doc()),
                );
                let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let far = if inwards { radius + w } else { radius - w };
                let ring = (far * far - radius * radius).abs() * phi / 2.0;
                let corners = if both { 2.0 } else { 1.0 };
                let half_gap = fmath::tan((TAU - phi) / 2.0);
                let shared = if both && deg == 335.0 {
                    (w - 22.0 * half_gap) * (w / half_gap - 22.0)
                } else if deg > 340.0 {
                    shared_with_start(TAU - phi, inwards)
                } else {
                    0.0
                };
                let want = 2.0 * (ring + corners * (w * l + w * w) - shared);
                assert_volume(&made.body, want, &what);
                assert_full(&made.body, &what);
                let said = made.faces.warnings.iter();
                let unmitred = |k: &WarningKind| matches!(k, WarningKind::CornerNotMitred { .. });
                assert!(!said.map(|w| &w.kind).any(unmitred), "{what}");
            }
        }
    }
}

/// `pieces` with its arc divided at each of `cuts`, in degrees from the arc's start.
fn divided(pieces: &[Piece], cuts: &[f64]) -> Vec<Piece> {
    let mut out = Vec::new();
    for piece in pieces {
        let mut rest = *piece;
        if let Piece::Arc { angle, .. } = *piece {
            let (mut from, whole) = (0.0, angle.to_degrees());
            for cut in cuts {
                let (part, on) = split_at(&rest, (cut - from) / (whole - from));
                out.push(part);
                (rest, from) = (on, *cut);
            }
        }
        out.push(rest);
    }
    out
}

/// The arc of 335 degrees of [`a_bar_round_a_long_arc_is_cut_at_its_corners`] given as two
/// and as three arcs of one circle, divided near its start, in the middle and near its end: the same
/// body as in one piece, the volume by hand as there. At 345 degrees with one line too.
#[test]
fn a_bar_round_a_long_arc_in_parts_is_cut_as_round_one_arc() {
    let (radius, w) = (30.0_f64, 8.0);
    let bar = polygon(&[[0.0, -1.0], [w, -1.0], [w, 1.0], [0.0, 1.0]]);
    let swept = |pieces: &[Piece], frame: &Frame| {
        sweep(
            &region(core::slice::from_ref(&bar)),
            frame,
            &path(pieces),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        )
    };
    let two: [&[f64]; 5] = [&[5.0], &[35.0], &[170.0], &[290.0], &[330.0]];
    let three: [&[f64]; 3] = [&[35.0, 170.0], &[170.0, 290.0], &[20.0, 315.0]];
    let mut wrong = Vec::new();
    for (inwards, l) in [(false, 20.0), (true, 8.0)] {
        for lines in [[false, true], [true, false], [true, true]] {
            for cuts in two.iter().chain(&three) {
                let what = format!("cut at {cuts:?}, lines {lines:?}, inwards {inwards}");
                let phi = f64::to_radians(335.0);
                let (pieces, frame) = long_arc((radius, phi), (l, FRAC_PI_2), lines, inwards);
                let made = match swept(&divided(&pieces, cuts), &frame) {
                    Ok(made) => made,
                    Err(e) => {
                        wrong.push(format!("{what}: {e:?}"));
                        continue;
                    }
                };
                let far = if inwards { radius + w } else { radius - w };
                let ring = (far * far - radius * radius).abs() * phi / 2.0;
                let half_gap = fmath::tan((TAU - phi) / 2.0);
                let (corners, shared) = if lines == [true, true] {
                    (2.0, (w - 22.0 * half_gap) * (w / half_gap - 22.0))
                } else {
                    (1.0, 0.0)
                };
                let want = 2.0 * (ring + corners * (w * l + w * w) - shared);
                let got = measure_to(&made.body, 1e-9).unwrap().volume;
                if (got - want).abs() > 1e-6 * want {
                    wrong.push(format!("{what}: {got:.4} for {want:.4}"));
                }
                assert_full(&made.body, &what);
                let said = made.faces.warnings.iter();
                let unmitred = |k: &WarningKind| matches!(k, WarningKind::CornerNotMitred { .. });
                assert!(!said.map(|w| &w.kind).any(unmitred), "{what}");

                if lines == [true, true] {
                    continue;
                }
                let phi = f64::to_radians(345.0);
                let (pieces, frame) = long_arc((radius, phi), (l, FRAC_PI_2), lines, inwards);
                let made = swept(&divided(&pieces, cuts), &frame).unwrap();
                let ring = (far * far - radius * radius).abs() * phi / 2.0;
                let want = 2.0 * (ring + w * l + w * w - shared_with_start(TAU - phi, inwards));
                assert_volume(&made.body, want, &what);
                assert_full(&made.body, &what);
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Two arcs that touch, of 1 radian and of a half turn, the second's centre 9e-6 nearer their joint, with a
/// line square to them at either end: each is swept as given, for the far corner lies 1.8e-5 from
/// where the first circle would end. A bar 2 wide and 1 high on the axis's side takes `(r^2 - (r - 2)^2) / 2` of
/// each arc's angle, `2 l` of each line and `2^2` at each corner. The path the other way round is the same.
#[test]
fn a_bar_round_two_arcs_that_nearly_share_a_circle_is_swept_as_they_are() {
    let bar = polygon(&[[0.0, -0.5], [2.0, -0.5], [2.0, 0.5], [0.0, 0.5]]);
    let (radius, l, by) = (10.0, 10.0, 9e-6);
    let (sin, cos) = fmath::sin_cos(1.0);
    let out = Vec3::new(cos, sin, 0.0);
    let (start, joint) = (p3(radius, 0.0, 0.0), Point3::ORIGIN + out * radius);
    let centre = Point3::ORIGIN + out * by;
    let end = centre - (joint - centre);
    let (foot, tip) = (start + Vec3::new(l, 0.0, 0.0), end - out * l);
    let arc = |centre, up: f64, start, angle| Piece::Arc {
        centre,
        axis: unit(0.0, 0.0, up),
        start,
        angle,
    };
    let on = vec![
        line(foot, start),
        arc(Point3::ORIGIN, 1.0, start, 1.0),
        arc(centre, 1.0, joint, PI),
        line(end, tip),
    ];
    let back = vec![
        line(tip, end),
        arc(centre, -1.0, end, PI),
        arc(Point3::ORIGIN, -1.0, joint, 1.0),
        line(start, foot),
    ];
    let side = Vec3::new(sin, -cos, 0.0);
    let frames = [
        Frame::new(foot, Vec3::new(-1.0, 0.0, 0.0), Vec3::new(0.0, -1.0, 0.0)),
        Frame::new(tip, out, side),
    ];
    let ring = |r: f64| (r * r - (r - 2.0) * (r - 2.0)) / 2.0;
    let want = ring(radius) + ring(radius - by) * PI + 2.0 * (2.0 * l + 4.0);
    for (pieces, frame) in [on, back].iter().zip(frames) {
        let made = sweep(
            &region(core::slice::from_ref(&bar)),
            &frame.unwrap(),
            &path(pieces),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        let got = measure_to(&made.body, 1e-9).unwrap().volume;
        assert!((got - want).abs() <= 1e-6, "{got} {want}");
        assert_full(&made.body, "two circles");
    }
}

/// The bar round an arc of 250 degrees in 32 parts with a line after it: with the work it takes it is the same
/// body, with less the budget's end is told, and a stop comes out as a stop.
#[test]
fn a_bar_round_an_arc_in_many_parts_ends_with_its_budget_and_its_stop() {
    let bar = polygon(&[[0.0, -1.0], [8.0, -1.0], [8.0, 1.0], [0.0, 1.0]]);
    let phi = f64::to_radians(250.0);
    let (pieces, frame) = long_arc((30.0, phi), (20.0, FRAC_PI_2), [false, true], false);
    let cuts: Vec<f64> = (1..32).map(|k| 250.0 * f64::from(k) / 32.0).collect();
    let given = path(&divided(&pieces, &cuts));
    let (doc, stop) = (doc(), Stop::new());
    let on = |own: &mut PlainCx, stop: &Stop| {
        let profile = region(core::slice::from_ref(&bar));
        let made = sweep(
            &profile,
            &frame,
            &given,
            &PLAIN,
            &mut own.cx_stopping(&doc, stop),
        );
        made.map(|m| measure_to(&m.body, 1e-9).unwrap().volume.to_bits())
    };
    let mut own = PlainCx::new();
    let whole = on(&mut own, &stop).unwrap();
    let work = own.charged();
    assert_eq!(on(&mut PlainCx::with_budget(work), &stop).unwrap(), whole);
    for grant in [0, 30, 100, work / 2, work - 1] {
        let e = on(&mut PlainCx::with_budget(grant), &stop).unwrap_err();
        let spent = matches!(e, MakeError::Unsupported(Unsupported::CrossingWork(_)));
        assert!(spent, "{grant} of {work}: {e:?}");
    }
    stop.set();
    let e = on(&mut PlainCx::new(), &stop).unwrap_err();
    assert!(matches!(e, MakeError::Stopped(_)), "{e:?}");
}

/// A bar 30 degrees off square round a D that starts with its arc: the same body with just the
/// work it takes, and the budget's end and a stop are told as such.
#[test]
fn a_bar_aslant_to_the_arc_of_a_d_ends_with_its_budget_and_its_stop() {
    let bar = polygon(&[[-4.0, 0.0], [0.0, 0.0], [0.0, 3.0], [-4.0, 3.0]]);
    let (phi, r) = (f64::to_radians(240.0), 20.0);
    let end = p3(r * fmath::sin(phi), r - r * fmath::cos(phi), 0.0);
    let given = path(&[
        Piece::Arc {
            centre: p3(0.0, r, 0.0),
            axis: unit(0.0, 0.0, 1.0),
            start: Point3::ORIGIN,
            angle: phi,
        },
        line(end, Point3::ORIGIN),
    ]);
    let (sin, cos) = fmath::sin_cos(f64::to_radians(30.0));
    let (z, x) = (Vec3::new(cos, -sin, 0.0), Vec3::new(sin, cos, 0.0));
    let frame = Frame::new(Point3::ORIGIN, z, x).unwrap();
    let (doc, stop) = (doc(), Stop::new());
    let on = |own: &mut PlainCx, stop: &Stop| {
        let profile = region(core::slice::from_ref(&bar));
        let cx = &mut own.cx_stopping(&doc, stop);
        let made = sweep(&profile, &frame, &given, &PLAIN, cx);
        made.map(|m| measure_to(&m.body, 1e-9).unwrap().volume.to_bits())
    };
    let mut own = PlainCx::new();
    let whole = on(&mut own, &stop).unwrap();
    let work = own.charged();
    assert_eq!(on(&mut PlainCx::with_budget(work), &stop).unwrap(), whole);
    for grant in [0, work / 2, work - 1] {
        let e = on(&mut PlainCx::with_budget(grant), &stop).unwrap_err();
        let spent = matches!(e, MakeError::Unsupported(Unsupported::CrossingWork(_)));
        assert!(spent, "{grant} of {work}: {e:?}");
    }
    stop.set();
    let e = on(&mut PlainCx::new(), &stop).unwrap_err();
    assert!(matches!(e, MakeError::Stopped(_)), "{e:?}");
}

/// Round a closed sector of 120 degrees and radius 3 a bar reaching 2 or 2.5 to either side loses its
/// inner wall along the arc whole. So it does with the arc in two or three parts, and the body is
/// the one round the undivided arc.
#[test]
fn a_wall_taken_whole_round_an_arc_is_taken_from_its_parts() {
    let phi = f64::to_radians(120.0);
    let start = p3(3.0, 0.0, 0.0);
    let end = p3(3.0 * fmath::cos(phi), 3.0 * fmath::sin(phi), 0.0);
    let pieces = [
        Piece::Arc {
            centre: Point3::ORIGIN,
            axis: unit(0.0, 0.0, 1.0),
            start,
            angle: phi,
        },
        line(end, Point3::ORIGIN),
        line(Point3::ORIGIN, start),
    ];
    let frame = Frame::new(start, Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
    for w in [2.0, 2.5] {
        let bar = polygon(&[[0.0, -w], [1.0, -w], [1.0, w], [0.0, w]]);
        let swept = |cuts: &[f64]| {
            let what = format!("{w}, cut at {cuts:?}");
            let made = sweep(
                &region(core::slice::from_ref(&bar)),
                &frame,
                &path(&divided(&pieces, cuts)),
                &PLAIN,
                &mut PlainCx::new().cx(&doc()),
            );
            let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert_full(&made.body, &what);
            measure_to(&made.body, 1e-9).unwrap().volume
        };
        let whole = swept(&[]);
        for cuts in [&[12.0][..], &[60.0], &[108.0], &[12.0, 60.0]] {
            let got = swept(cuts);
            assert!((got - whole).abs() <= 1e-6, "{w} {cuts:?}: {got} {whole}");
        }
    }
}

/// The bar of [`a_bar_round_a_long_arc_is_cut_at_its_corners`] with a hole from 2 to 6
/// across and 1 high, a line out after the arc. A strip `a` from the path is `a` longer on either
/// side of the corner, so the hole takes the ring from 24 to 28, `4 l`, and `6^2 - 2^2`.
#[test]
fn a_holed_bar_round_a_long_arc_is_cut_at_its_corner() {
    let (radius, w, l) = (30.0_f64, 8.0, 20.0);
    let bar = polygon(&[[0.0, -1.0], [w, -1.0], [w, 1.0], [0.0, 1.0]]);
    let hole = polygon(&[[2.0, -0.5], [2.0, 0.5], [6.0, 0.5], [6.0, -0.5]]);
    for deg in [310.0, 325.0] {
        let phi = f64::to_radians(deg);
        let (pieces, frame) = long_arc((radius, phi), (l, FRAC_PI_2), [false, true], false);
        let made = sweep(
            &region(&[bar.clone(), hole.clone()]),
            &frame,
            &path(&pieces),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        );
        let made = made.unwrap_or_else(|e| panic!("{deg}: {e:?}"));
        let outer = 2.0 * ((900.0 - 484.0) * phi / 2.0 + w * l + w * w);
        let inner = (784.0 - 576.0) * phi / 2.0 + 4.0 * l + 32.0;
        let what = format!("{deg} degrees, a hole");
        assert_volume(&made.body, outer - inner, &what);
        assert_full(&made.body, &what);
    }
}

/// The bar of [`a_bar_round_a_long_arc_is_cut_at_its_corners`] where the line out of the
/// arc climbs 1e-7 a unit, too little to move a point of the bar by the zone (38 x 1e-7), and where it
/// is flat, both ways along the path: one volume, by hand as there.
#[test]
fn a_bar_round_a_long_arc_is_whole_where_the_line_out_of_it_climbs_a_hair() {
    let (radius, w, l) = (30.0_f64, 8.0, 20.0);
    let bar = polygon(&[[0.0, -1.0], [w, -1.0], [w, 1.0], [0.0, 1.0]]);
    let mut wrong = Vec::new();
    for (deg, climb) in [(310.0, 0.0), (310.0, 1e-7), (335.0, 0.0), (335.0, 1e-7)] {
        let phi = f64::to_radians(deg);
        let (sin, cos) = fmath::sin_cos(phi);
        let start = p3(radius, 0.0, 0.0);
        let joint = p3(radius * cos, radius * sin, 0.0);
        let far = radius - w;
        let want = 2.0 * ((radius * radius - far * far) * phi / 2.0 + w * l + w * w);
        let out = unit(cos, sin, climb).as_vec();
        let end = joint + out * l;
        let arc = |start, z| Piece::Arc {
            centre: Point3::ORIGIN,
            axis: unit(0.0, 0.0, z),
            start,
            angle: phi,
        };
        let there = (
            [arc(start, 1.0), line(joint, end)],
            Frame::new(start, Vec3::new(0.0, 1.0, 0.0), Vec3::new(-1.0, 0.0, 0.0)),
        );
        let back = (
            [line(end, joint), arc(joint, -1.0)],
            Frame::new(end, out * -1.0, Vec3::new(-sin, cos, 0.0)),
        );
        for (way, (pieces, frame)) in [("there", there), ("back", back)] {
            let what = format!("{deg} degrees, climb {climb}, {way}");
            let made = sweep(
                &region(core::slice::from_ref(&bar)),
                &frame.unwrap(),
                &path(&pieces),
                &PLAIN,
                &mut PlainCx::new().cx(&doc()),
            );
            let body = match made {
                Ok(made) => made.body,
                Err(e) => {
                    wrong.push(format!("{what}: {e:?}"));
                    continue;
                }
            };
            let volume = measure_to(&body, 1e-9).unwrap().volume;
            if (volume - want).abs() > 1e-6 * want {
                wrong.push(format!("{what}: {volume} for {want}"));
            }
            assert_full(&body, &what);
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// PF3571: the circular segment of 300 degrees (radius 3) with a holed bar, `[-w, w]` 1 high
/// less the hole `[-w / 2, w / 5]` from 0.3 to 0.7 up. At `w = 2.5` each hole's wall is cut where
/// its runs meet too, and the body is the plain bar's less the hole's own swept set, 0.4 high
/// (PF11426). At 3 the bar reaches the arc's axis, and the swept points and the corners' outer
/// wedges hold 98.810433 (the pin's 94.267501 is short).
#[test]
fn a_holed_bar_round_a_circular_segment_is_whole_where_its_arc_comes_back() {
    let (radius, phi): (f64, f64) = (3.0, f64::to_radians(300.0));
    let start = p3(radius, 0.0, 0.0);
    let end = p3(radius * fmath::cos(phi), radius * fmath::sin(phi), 0.0);
    let pieces = [
        Piece::Arc {
            centre: Point3::ORIGIN,
            axis: unit(0.0, 0.0, 1.0),
            start,
            angle: phi,
        },
        line(end, start),
    ];
    let frame = Frame::new(start, Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
    for (w, right) in [(2.5, 82.013_201_131_4), (3.0, 98.810_433)] {
        let bar = polygon(&[[0.0, -w], [1.0, -w], [1.0, w], [0.0, w]]);
        let hole = polygon(&[
            [0.3, -0.5 * w],
            [0.3, 0.2 * w],
            [0.7, 0.2 * w],
            [0.7, -0.5 * w],
        ]);
        let made = sweep(
            &region(&[bar, hole]),
            &frame,
            &path(&pieces),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        let got = measure_to(&made.body, 1e-9).unwrap().volume;
        assert!((got - right).abs() < 1e-6, "{w}: {got} for {right}");
        assert_full(&made.body, "holed segment");
    }
}

/// The plain sweep of the triangle with corners `(-22, 0)`, `(-18, 0)` and `(-22, 4)` in
/// `x` and `z` drawn on the plane `y = at`, square to `+y`.
fn triangle_at(at: f64, pieces: &[Piece]) -> Result<Brep, MakeError> {
    let frame = Frame::new(
        p3(0.0, at, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    // the frame's y axis is -z
    let tri = polygon(&[[-22.0, 0.0], [-18.0, 0.0], [-22.0, -4.0]]);
    sweep(
        &region(&[tri]),
        &frame,
        &path(pieces),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .map(|m| m.body)
}

/// KC-2 (SolidCraft's `at_path_start`): a triangle drawn half way up the first leg of a
/// path with a corner is carried back to the start by the sweep's own motion, and sweeps
/// the body the triangle drawn at the start sweeps (SolidCraft's
/// `a_sweep_follows_the_whole_path_from_a_profile_drawn_part_way_along_it`, its corner case).
#[test]
fn a_profile_drawn_part_way_along_a_cornered_path_sweeps_the_whole_path() {
    let pieces = polyline(&[
        p3(-20.0, -15.0, 0.0),
        p3(-20.0, 15.0, 0.0),
        p3(10.0, 15.0, 0.0),
    ]);
    let want = measure_to(&triangle_at(-15.0, &pieces).unwrap(), 1e-9).unwrap();
    let got = measure_to(&triangle_at(0.0, &pieces).unwrap(), 1e-9).unwrap();
    assert_within(got.volume, got.error.volume, want.volume, "volume");
    assert_within(got.area, got.error.area, want.area, "area");
    assert!(
        (got.first - want.first).length() <= 1e-9 * want.first.length(),
        "first moment"
    );
}

/// SolidCraft's `a_sweep_follows_the_whole_path_from_a_profile_drawn_part_way_along_it`
/// itself: up a line and on round a quarter bend tangent to it, a smooth open path, the
/// triangle drawn half way up the line sweeps the body the triangle drawn at the start
/// sweeps (the 12-06 ruling: SolidCraft's body, where the pin carried the profile on from
/// where it lies, PF1046).
#[test]
fn a_profile_drawn_part_way_along_a_smooth_path_sweeps_the_whole_path() {
    let pieces = [
        line(p3(-20.0, -15.0, 0.0), p3(-20.0, 15.0, 0.0)),
        Piece::Arc {
            centre: p3(-15.0, 15.0, 0.0),
            axis: unit(0.0, 0.0, -1.0),
            start: p3(-20.0, 15.0, 0.0),
            angle: FRAC_PI_2,
        },
    ];
    let want = measure_to(&triangle_at(-15.0, &pieces).unwrap(), 1e-9).unwrap();
    let got = measure_to(&triangle_at(0.0, &pieces).unwrap(), 1e-9).unwrap();
    assert_within(got.volume, got.error.volume, want.volume, "volume");
    assert_within(got.area, got.error.area, want.area, "area");
    assert!(
        (got.first - want.first).length() <= 1e-9 * want.first.length(),
        "first moment"
    );
}

/// The triangle with corners `(-2, 0)`, `(2, 0)` and `(-2, 4)` about the path's point in
/// `x` and `z`, drawn on the plane `y = at` through the line `x = -20`, square to `+y`, swept
/// by the law `frame`.
fn triangle_on_path_at(at: f64, pieces: &[Piece], frame: &PathFrame) -> Result<Brep, MakeError> {
    let plane = Frame::new(
        p3(-20.0, at, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    // the frame's y axis is -z
    let tri = polygon(&[[-2.0, 0.0], [2.0, 0.0], [-2.0, -4.0]]);
    sweep(
        &region(&[tri]),
        &plane,
        &path(pieces),
        frame,
        &mut PlainCx::new().cx(&doc()),
    )
    .map(|m| m.body)
}

/// The oracle's tolerances for a law sweep's body: a scaled or twisted wall's rails are rows
/// of its net, each within the net's certified bound of the definition the pcurves lie on,
/// at most the aim (SD141: fitted to the aim, cut at the path's joints; the net halved
/// towards a joint was finer than that by accident).
fn within_nets(body: &Brep) -> Tolerance {
    let bound = body
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Procedural(p) => Some(p.bound()),
            _ => None,
        })
        .fold(0.0_f64, f64::max);
    assert!(bound <= 5e-6, "{bound}");
    Tolerance {
        space: bound.max(Tolerance::default().space),
        ..Tolerance::default()
    }
}

/// PF1788 (SolidCraft's `a_controlled_sweep_takes_a_profile_drawn_part_way_along_its_path_as_its_start`,
/// "scaled", drawn at the path's start): up a line of 30 and round a quarter bend of radius 5,
/// the triangle scaled to 1.5 at the end. Untwisted, it reaches only `2 x 1.5 = 3` towards the
/// bend's centre, clear of its axis; its reach in every direction, `sqrt(20) x 1.5 = 6.708`,
/// is not, and refused it `TightArc` (that bound holds only under a twist, which may turn any
/// point to face the axis). The volume in closed form: the scale `s` runs linearly over the
/// length `L = 30 + 5 pi / 2`, the section `8 s^2`; on the bend its centroid is `5 + 2 s / 3`
/// from the axis (Pappus, slice by slice), so `V = 8 int s^2 dl + 8 / 5 int (5 s^2 + 2/3 s^3) dl`
/// with `dl = 2 L ds`.
#[test]
fn a_scaled_profile_swept_round_a_bend_is_clear_of_its_axis_by_its_reach_towards_it() {
    let pieces = [
        line(p3(-20.0, -15.0, 0.0), p3(-20.0, 15.0, 0.0)),
        Piece::Arc {
            centre: p3(-15.0, 15.0, 0.0),
            axis: unit(0.0, 0.0, -1.0),
            start: p3(-20.0, 15.0, 0.0),
            angle: FRAC_PI_2,
        },
    ];
    let scaled = |end_scale| {
        PathFrame::Shaped(Shape {
            end_scale,
            ..Shape::PLAIN
        })
    };
    let body = triangle_on_path_at(-15.0, &pieces, &scaled(1.5)).unwrap();
    let length = 30.0 + 2.5 * PI;
    let s1 = 1.0 + 0.5 * 30.0 / length;
    let (s3, s4) = (s1 * s1 * s1, s1 * s1 * s1 * s1);
    let (cube, fourth) = (3.375, 5.0625);
    let want = 8.0 * 2.0 * length * (s3 - 1.0) / 3.0
        + 1.6 * 2.0 * length * (5.0 * (cube - s3) / 3.0 + (fourth - s4) / 6.0);
    let got = measure_to(&body, 1e-10).unwrap();
    assert_within(got.volume, got.error.volume, want, "scaled round the bend");
    let bad = violations(&body.edit(), within_nets(&body));
    assert!(bad.is_empty(), "{bad:?}");
    // Scaled to 3 it reaches 6 towards the centre, past the radius 5: refused by name.
    match triangle_on_path_at(-15.0, &pieces, &scaled(3.0)) {
        Err(MakeError::Refused(Refusal::TightArc {
            piece: 1,
            radius,
            reach,
        })) => {
            assert!((radius - 5.0).abs() <= 1e-12, "{radius}");
            assert!((reach - 6.0).abs() <= 1e-12, "{reach}");
        }
        other => panic!("{:?}", other.map(|_| ())),
    }
    // Twisted, the reach in every direction holds: scaled 1.5 the triangle may turn its far
    // corner, `sqrt(20) x 1.5` out, to the axis.
    let twisted = PathFrame::Shaped(Shape {
        twist: PI / 3.0,
        end_scale: 1.5,
        ..Shape::PLAIN
    });
    match triangle_on_path_at(-15.0, &pieces, &twisted) {
        Err(MakeError::Refused(Refusal::TightArc {
            piece: 1, reach, ..
        })) => {
            assert!((reach - 20.0_f64.sqrt() * 1.5).abs() <= 1e-12, "{reach}");
        }
        other => panic!("{:?}", other.map(|_| ())),
    }
}

/// The body of a profile drawn part way along a smooth open path covers the path exactly
/// (rulings 12-06 SWEEP: PROFILE PART WAY ALONG A SMOOTH OPEN PATH): the unit square drawn
/// square to a line of 10 at 4 along it runs from the line's start to its end, `z` in
/// `[0, 10]` (PF1046's carry from where it lies ran `[4, 14]`), the prism `10`.
#[test]
fn a_profile_drawn_part_way_along_a_line_covers_the_line_exactly() {
    let pieces = polyline(&[Point3::ORIGIN, p3(0.0, 0.0, 10.0)]);
    let at = Frame::new(
        p3(0.0, 0.0, 4.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let m = sweep(
        &region(&[square(1.0)]),
        &at,
        &path(&pieces),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let zs: Vec<f64> = m.body.vertices().map(|v| v.point().z).collect();
    let (lo, hi) = zs
        .iter()
        .fold((f64::MAX, f64::MIN), |(a, b), &z| (a.min(z), b.max(z)));
    assert!(
        lo.abs() <= 1e-12 && (hi - 10.0).abs() <= 1e-12,
        "z in [{lo}, {hi}]"
    );
    assert_volume(&m.body, 10.0, "prism");
}

/// The same round a closed path: a triangle drawn on the second leg of a square, its plane
/// crossing the first and the third legs too; the crossing nearest it is carried back.
#[test]
fn a_profile_drawn_on_a_closed_path_is_carried_back_from_the_crossing_nearest_it() {
    let pieces = polyline(&[
        p3(-20.0, -15.0, 0.0),
        p3(-20.0, 15.0, 0.0),
        p3(20.0, 15.0, 0.0),
        p3(20.0, -15.0, 0.0),
        p3(-20.0, -15.0, 0.0),
    ]);
    let frame = |at: Point3, z: Vec3, x: Vec3| Frame::new(at, z, x).unwrap();
    let tri = polygon(&[[-2.0, 0.0], [2.0, 0.0], [-2.0, -4.0]]);
    let sweep_from = |f: Frame| {
        let m = sweep(
            &region(std::slice::from_ref(&tri)),
            &f,
            &path(&pieces),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        measure_to(&m.body, 1e-9).unwrap()
    };
    let y = Vec3::new(0.0, 1.0, 0.0);
    let want = sweep_from(frame(p3(-20.0, -15.0, 0.0), y, Vec3::new(1.0, 0.0, 0.0)));
    // on the top leg at x = 0, heading +x; its plane x = 0 crosses the bottom leg too, farther
    let got = sweep_from(frame(
        p3(0.0, 15.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
    ));
    assert_within(got.volume, got.error.volume, want.volume, "volume");
    assert_within(got.area, got.error.area, want.area, "area");
}

/// A profile a thousandth off square that reaches inside a corner beside an arc: refused, the
/// corner told, before any corner is cut, so a corner's curve, which holds only under a square profile, is never used.
#[test]
fn a_leaning_profile_on_a_path_with_an_arc_beside_a_corner_is_refused() {
    let x = Vec3::new(1.0, 0.0, 0.0);
    let y = Vec3::new(0.0, 1.0, 0.0);
    let pieces = [
        Piece::Line {
            from: Point3::ORIGIN,
            to: p3(20.0, 0.0, 0.0),
        },
        Piece::Arc {
            centre: p3(12.0, 0.0, 0.0),
            axis: UnitVec3::Z,
            start: p3(20.0, 0.0, 0.0),
            angle: 1.2,
        },
    ];
    let path = Path::new(&pieces, doc().resolution()).unwrap();
    for lean in [0.1, -0.1, 1e-3] {
        let (sin, cos) = fmath::sin_cos(lean);
        let plane = Frame::new(Point3::ORIGIN, x * cos + y * sin, y * cos - x * sin).unwrap();
        let region = Region::new(
            vec![Segment::circle(Point2::new(0.0, 0.0), 1.0, Sense::Forward)],
            Vec::new(),
            doc().resolution(),
        )
        .unwrap();
        let made = sweep(
            &region,
            &plane,
            &path,
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        );
        assert!(
            matches!(
                made,
                Err(MakeError::Unsupported(Unsupported::CornerCurved {
                    corner: 0
                }))
            ),
            "lean {lean}: {:?}",
            made.map(|m| m.body.faces().count())
        );
    }
}

/// A profile whose plane misses a path with a corner is carried back from the path's nearest
/// point (PF3443, SolidCraft's `at_path_start`), here the corner, but the walls round a corner
/// need the plane through the start: refused. SolidCraft refuses it too (the carried profile
/// "lies along the path where the sweep starts").
#[test]
fn a_profile_whose_plane_misses_a_cornered_path_is_refused() {
    let pieces = polyline(&[
        p3(-20.0, -15.0, 0.0),
        p3(-20.0, 15.0, 0.0),
        p3(10.0, 15.0, 0.0),
    ]);
    let e = triangle_at(20.0, &pieces).unwrap_err();
    assert!(
        matches!(e, MakeError::Refused(Refusal::Placement { .. })),
        "{e:?}"
    );
}

/// PF3443 (SolidCraft's `at_path_start`): a profile square to a line but past its end, its
/// plane missing the path, is carried back from the path's nearest point (the end), so it
/// travels with the path and ends where it lies: the body the triangle drawn at the start
/// sweeps, 5 further on (volume and area the same, the first moment moved 5 along +y). The
/// pin (1dd23931a8) builds the box y = -10..20, volume 240; carried from where it lies it
/// would run y = 20..50.
#[test]
fn a_profile_past_a_lines_end_travels_with_the_line() {
    let pieces = [line(p3(-20.0, -15.0, 0.0), p3(-20.0, 15.0, 0.0))];
    let at_start = measure_to(&triangle_at(-15.0, &pieces).unwrap(), 1e-9).unwrap();
    let past = triangle_at(20.0, &pieces).unwrap();
    let got = measure_to(&past, 1e-9).unwrap();
    assert_within(got.volume, got.error.volume, 240.0, "volume");
    assert_within(got.area, got.error.area, at_start.area, "area");
    let moved = at_start.first + Vec3::new(0.0, 5.0 * at_start.volume, 0.0);
    assert!(
        (got.first - moved).length() <= 1e-9 * moved.length(),
        "first moment {:?} vs {moved:?}",
        got.first
    );
}

#[test]
fn refuses_an_arc_past_a_turn() {
    let pieces = [Piece::Arc {
        centre: p3(10.0, 0.0, 0.0),
        axis: unit(0.0, 1.0, 0.0),
        start: Point3::ORIGIN,
        angle: 1.5 * TAU,
    }];
    let e = refusal(&[square(1.0)], &plain(), &pieces);
    assert!(
        matches!(e, MakeError::Refused(Refusal::ArcTurn { piece: 0, .. })),
        "{e:?}"
    );
}

/// Out of its plane, a closed polyline brings the frame back turned (here by 60 degrees: a
/// square's corners would match again only at 90), which the exact walls refuse. PF4922: the
/// turn is read up front ([`comes_back_turned`]), so `scx_paths::sweep_point_path` takes such
/// a loop on its skin instead, which spreads the turn along it (scx-paths
/// `a_closed_polyline_that_turns_the_profile_is_skinned`: the square's area times the length).
#[test]
fn refuses_a_closed_path_that_turns_the_profile() {
    let pieces = polyline(&[
        Point3::ORIGIN,
        p3(0.0, 0.0, 10.0),
        p3(10.0, 0.0, 10.0),
        p3(0.0, 10.0, 0.0),
        Point3::ORIGIN,
    ]);
    let e = refusal(&[square(1.0)], &plain(), &pieces);
    assert!(
        matches!(e, MakeError::Refused(Refusal::ClosedTurned { .. })),
        "{e:?}"
    );
    let res = doc().resolution();
    assert!(comes_back_turned(
        &path(&pieces),
        &PLAIN,
        &plain(),
        fmath::hypot(0.5, 0.5),
        res
    ));
}

/// The pin's `rounded_loop` (solidcore-sweep `sweep/segments.rs` tests): legs `(direction,
/// length)` from the origin, each line followed by a quarter arc of radius `r` onto the next
/// leg's direction.
fn rounded_loop(legs: &[(Vec3, f64)], r: f64) -> Vec<Piece> {
    let mut at = Point3::ORIGIN;
    let mut out = Vec::new();
    for (i, &(d, leg)) in legs.iter().enumerate() {
        let (next, _) = legs[(i + 1) % legs.len()];
        let end = at + d * leg;
        out.push(line(at, end));
        let centre = end + next * r;
        out.push(Piece::Arc {
            centre,
            axis: d.cross(next).normalized().unwrap(),
            start: end,
            angle: FRAC_PI_2,
        });
        at = centre + d * r;
    }
    out
}

/// The pin's `a_closed_path_whose_frame_comes_back_turned_is_refused` (a6b0e4fa843, the
/// #30761 review), PF4922: legs +x 6, +y 4, +z 4, +y 4, -z 4, -y 2, -x 6 and -y 6, rounded
/// with radius 1, close smoothly without crossing, and bring the frame back with its y and z
/// axes turned half a turn. The exact walls refuse the loop before building any wall, as a
/// solid and as a sheet (`Refusal::ClosedTurned`; the pin's segments sweep refuses it as
/// invalid input), and [`comes_back_turned`] says so up front, so `scx_paths` skins it (as
/// the pin's curve sweep then builds it). A rounded square in `z = 0`, whose turns add up to
/// a whole turn about `z`, brings the frame back and sweeps Pappus' solid.
#[test]
fn a_closed_loop_whose_frame_comes_back_turned_is_refused() {
    let (x, y, z) = (Vec3::X, Vec3::Y, Vec3::Z);
    let twisted = rounded_loop(
        &[
            (x, 6.0),
            (y, 4.0),
            (z, 4.0),
            (y, 4.0),
            (-z, 4.0),
            (-y, 2.0),
            (-x, 6.0),
            (-y, 6.0),
        ],
        1.0,
    );
    // the pin's profile: the rectangle 0 <= y <= 0.5, |z| <= 0.15 in the plane x = 0
    let start = Frame::new(Point3::ORIGIN, x, y).unwrap();
    let rect = polygon(&[[0.0, -0.15], [0.5, -0.15], [0.5, 0.15], [0.0, 0.15]]);
    let res = doc().resolution();
    let reach = fmath::hypot(0.5, 0.15);
    assert!(comes_back_turned(
        &path(&twisted),
        &PLAIN,
        &start,
        reach,
        res
    ));
    let e = refusal(&[rect], &start, &twisted);
    assert!(
        matches!(e, MakeError::Refused(Refusal::ClosedTurned { .. })),
        "{e:?}"
    );
    let chain = Polycurve::new(
        vec![Segment::line(
            Point2::new(0.0, -0.15),
            Point2::new(0.5, 0.15),
        )],
        res,
    )
    .unwrap();
    let e = sweep_open(
        &chain,
        &start,
        &path(&twisted),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    assert!(
        matches!(e, MakeError::Refused(Refusal::ClosedTurned { .. })),
        "{e:?}"
    );
    let flat = rounded_loop(&[(x, 4.0), (y, 4.0), (-x, 4.0), (-y, 4.0)], 1.0);
    assert!(!comes_back_turned(&path(&flat), &PLAIN, &start, reach, res));
    let centred = square(0.4);
    let m = sweep(
        &region(&[centred]),
        &start,
        &path(&flat),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let got = measure_to(&m.body, 1e-9).unwrap();
    assert_within(
        got.volume,
        got.error.volume,
        0.16 * (16.0 + 2.0 * PI),
        "flat loop",
    );
}

/// A quarter turn about +y round `centre` from `start`, which turns a heading of +z to +x
/// (and +x to -z, -z to -x, -x to +z).
fn corner(centre: Point3, start: Point3) -> Piece {
    Piece::Arc {
        centre,
        axis: unit(0.0, 1.0, 0.0),
        start,
        angle: FRAC_PI_2,
    }
}

/// The area of the square of side `s` with its corners rounded to radius `r`.
fn rounded_square_area(s: f64, r: f64) -> f64 {
    s * s - (4.0 - PI) * r * r
}

/// Its perimeter.
fn rounded_square_perimeter(s: f64, r: f64) -> f64 {
    4.0 * (s - 2.0 * r) + TAU * r
}

/// A 3 x 2 bar round the closed 40 x 40 square path with corners of radius 3, reaching 2
/// inside the path and 1 outside: clear of the corners' centres, so one closed sweep. The
/// frame between the rounded squares of side 42 (corner radius 4) and 36 (radius 1), 2
/// thick, in closed form.
#[test]
fn a_bar_round_a_rounded_square_clear_of_its_bends_is_the_frame_between_them() {
    let pieces = [
        line(Point3::ORIGIN, p3(0.0, 0.0, 34.0)),
        corner(p3(3.0, 0.0, 34.0), p3(0.0, 0.0, 34.0)),
        line(p3(3.0, 0.0, 37.0), p3(37.0, 0.0, 37.0)),
        corner(p3(37.0, 0.0, 34.0), p3(37.0, 0.0, 37.0)),
        line(p3(40.0, 0.0, 34.0), p3(40.0, 0.0, 0.0)),
        corner(p3(37.0, 0.0, 0.0), p3(40.0, 0.0, 0.0)),
        line(p3(37.0, 0.0, -3.0), p3(3.0, 0.0, -3.0)),
        corner(p3(3.0, 0.0, 0.0), p3(3.0, 0.0, -3.0)),
    ];
    // Inside the path is +x at the start.
    let bar = polygon(&[[-1.0, -1.0], [2.0, -1.0], [2.0, 1.0], [-1.0, 1.0]]);
    let (b, f) = make(&[bar], &pieces);
    assert!(f.start.is_empty() && f.end.is_empty());
    assert_closed(&b, 0, 2);
    let (outer, inner) = (
        rounded_square_area(42.0, 4.0),
        rounded_square_area(36.0, 1.0),
    );
    let volume = 2.0 * (outer - inner);
    let area = 2.0 * (outer - inner)
        + 2.0 * (rounded_square_perimeter(42.0, 4.0) + rounded_square_perimeter(36.0, 1.0));
    assert_mass(&b, [volume, area], "rounded frame");
}

/// A circle of radius `s / 10` round a mitred L of two arms of `s`, at s = 1e4, 1e5 and
/// 1e6 with the document's resolution scaled with it: four faces (two walls, two caps), a
/// closed solid, and the straight tube's volume and area, `π r² 2s` and
/// `2π r 2s + 2π r²` (the mitre plane bisects the corner).
#[test]
fn a_mitred_elbow_builds_at_any_size() {
    for s in [1e4, 1e5, 1e6] {
        let r = 0.1 * s;
        let d = Document::with_resolution(Resolution::new(Length::from_mm(1e-8 * s)).unwrap());
        let profile = Region::new(
            vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
            vec![],
            d.resolution(),
        )
        .unwrap();
        let pieces = polyline(&[Point3::ORIGIN, p3(0.0, 0.0, s), p3(s, 0.0, s)]);
        let path = Path::new(&pieces, d.resolution()).unwrap();
        let m = sweep(
            &profile,
            &plain(),
            &path,
            &PLAIN,
            &mut PlainCx::new().cx(&d),
        )
        .unwrap_or_else(|e| panic!("{s}: {e}"));
        assert_eq!(m.body.faces().len(), 4, "{s}");
        let bad = violations(&m.body.edit(), Tolerance::default());
        assert!(bad.is_empty(), "{s}: {bad:?}");
        assert_eq!(m.body.shells().len(), 2, "{s}");
        let want = [PI * r * r * 2.0 * s, TAU * r * 2.0 * s + TAU * r * r];
        assert_mass(&m.body, want, &format!("elbow at {s}"));
    }
}

// ---- A profile reaching an arc piece's axis (#23447, #23517) ------------------------------

/// The closed path round the rectangle `x in [0, a]`, `z in [-b/2, b/2]` with its corners
/// rounded to `r`, from the origin along `+z` (inside is `+x`): nine pieces, a line split at
/// the start.
fn rounded_rectangle(a: f64, b: f64, r: f64) -> Vec<Piece> {
    let (h, w) = (0.5 * b, a);
    vec![
        line(Point3::ORIGIN, p3(0.0, 0.0, h - r)),
        corner(p3(r, 0.0, h - r), p3(0.0, 0.0, h - r)),
        line(p3(r, 0.0, h), p3(w - r, 0.0, h)),
        corner(p3(w - r, 0.0, h - r), p3(w - r, 0.0, h)),
        line(p3(w, 0.0, h - r), p3(w, 0.0, r - h)),
        corner(p3(w - r, 0.0, r - h), p3(w, 0.0, r - h)),
        line(p3(w - r, 0.0, -h), p3(r, 0.0, -h)),
        corner(p3(r, 0.0, r - h), p3(r, 0.0, -h)),
        line(p3(0.0, 0.0, r - h), Point3::ORIGIN),
    ]
}

/// Its length.
fn rounded_rectangle_length(a: f64, b: f64, r: f64) -> f64 {
    2.0 * (a - 2.0 * r) + 2.0 * (b - 2.0 * r) + TAU * r
}

/// The closed path round the regular polygon of `sides` straight sides of `s` with its
/// corners rounded to `r`, from the origin along `+z`, turning towards `+x`.
fn rounded_polygon(sides: usize, s: f64, r: f64) -> Vec<Piece> {
    let turn = TAU / sides as f64;
    // The quarter turn about +y takes +z to +x: (x, z) -> (x cos + z sin, z cos - x sin).
    let rot = |v: [f64; 2], t: f64| {
        let (c, sn) = (fmath::cos(t), fmath::sin(t));
        [v[0] * c + v[1] * sn, v[1] * c - v[0] * sn]
    };
    let (mut p, mut h, mut n) = ([0.0, 0.0], [0.0, 1.0], [1.0, 0.0]);
    let mut pieces = Vec::new();
    for _ in 0..sides {
        let q = [p[0] + s * h[0], p[1] + s * h[1]];
        pieces.push(line(p3(p[0], 0.0, p[1]), p3(q[0], 0.0, q[1])));
        let c = [q[0] + r * n[0], q[1] + r * n[1]];
        pieces.push(Piece::Arc {
            centre: p3(c[0], 0.0, c[1]),
            axis: unit(0.0, 1.0, 0.0),
            start: p3(q[0], 0.0, q[1]),
            angle: turn,
        });
        let back = rot([q[0] - c[0], q[1] - c[1]], turn);
        p = [c[0] + back[0], c[1] + back[1]];
        (h, n) = (rot(h, turn), rot(n, turn));
    }
    pieces
}

/// The `2 w x t` rectangle across the path, its inner edge at `x = w`.
fn across(w: f64, t: f64) -> Vec<Seg> {
    polygon(&[[-w, 0.0], [w, 0.0], [w, t], [-w, t]])
}

fn assert_volume(b: &Brep, want: f64, what: &str) {
    let m = measure_to(b, 1e-9).unwrap();
    assert_within(m.volume, m.error.volume, want, &format!("{what}: volume"));
}

/// #23447: a 4 x 1 bar round the 40 x 20 rectangle with corners of radius 2, its inner edge
/// on the corners' centres. Each corner turns that edge about its own axis: no wall there,
/// one closed solid of 32 faces (four walls on each line, three on each corner), and
/// Pappus's volume and area, `A L` and `P L` (the edge on the axis sweeps nothing).
#[test]
fn a_closed_sweep_whose_inner_edge_lies_on_the_corner_centres_is_a_solid() {
    let length = rounded_rectangle_length(40.0, 20.0, 2.0);
    let (b, f) = make(&[across(2.0, 1.0)], &rounded_rectangle(40.0, 20.0, 2.0));
    assert!(f.start.is_empty() && f.end.is_empty());
    assert_closed(&b, 0, 2);
    assert_eq!(b.faces().len(), 32);
    assert_eq!(kinds(&b, &f.walls[0][0]), ["plane"; 4]);
    assert_eq!(
        kinds(&b, &f.walls[1][0]),
        ["plane", "on axis", "plane", "cylinder"]
    );
    // 4 (2 (40 - 4) + 2 (20 - 4) + 4 pi), the pin's figure
    assert_mass(&b, [4.0 * length, 10.0 * length], "on the centres");
    assert!((4.0 * length - 466.265_482_457_436_7).abs() < 1e-9);
}

/// Narrower bars keep clear of the centres and build as before; a wider one passes them and
/// is swept by sides at each corner (PF3072, SolidCraft's `swept_run`, #12126): the frame
/// between the outward offset, corners of radius `2 + w`, and the inward one, sharp
/// (solidcore's own `sweep_placed` refuses it, #25232; SolidCraft builds it).
#[test]
fn a_bar_short_of_the_corner_centres_builds_and_one_past_them_is_swept_by_sides() {
    let pieces = rounded_rectangle(40.0, 20.0, 2.0);
    let length = rounded_rectangle_length(40.0, 20.0, 2.0);
    let (b, _) = make(&[across(1.9, 1.0)], &pieces);
    assert_closed(&b, 0, 2);
    assert_mass(&b, [3.8 * length, 9.6 * length], "w 1.9");
    let w = 1.999_999;
    let (b, _) = make(&[across(w, 1.0)], &pieces);
    assert_closed(&b, 0, 2);
    assert_volume(&b, 2.0 * w * length, "w 2 - 1e-6");
    let w = 2.1;
    let (b, _) = make(&[across(w, 1.0)], &pieces);
    assert_full(&b, "w 2.1");
    let outer = (40.0 + 2.0 * w) * (20.0 + 2.0 * w) - (4.0 - PI) * (2.0 + w) * (2.0 + w);
    assert_volume(&b, outer - (40.0 - 2.0 * w) * (20.0 - 2.0 * w), "w 2.1");
}

/// The bar's half width equal to the corner radius, for radii 0.5, 1, 3 and 5: Pappus's
/// volume `2 r L` and area `2 (2 r + 1) L`.
#[test]
fn bars_on_the_centres_of_corners_of_any_radius_are_solids() {
    for r in [0.5, 1.0, 3.0, 5.0] {
        let length = rounded_rectangle_length(40.0, 20.0, r);
        let (b, _) = make(&[across(r, 1.0)], &rounded_rectangle(40.0, 20.0, r));
        assert_closed(&b, 0, 2);
        assert_mass(
            &b,
            [2.0 * r * length, 2.0 * (2.0 * r + 1.0) * length],
            &format!("r {r}"),
        );
    }
}

/// The bar with its two outer corners rounded to `p = 0.25`, its inner edge on the
/// centres: each corner turns the profile about its axis, `2 pi` in all, so the volume is
/// `A l + 2 pi (r A - M)` and the area `P l + 2 pi (r P - S)` (`l` the lines' length, `M`
/// and `S` the profile's and its outline's first moments in `x`).
#[test]
fn a_bar_with_rounded_outer_corners_on_the_centres_is_a_solid() {
    let (r, p) = (2.0, 0.25);
    let bar = vec![
        ln([-2.0 + p, 0.0], [2.0, 0.0]),
        ln([2.0, 0.0], [2.0, 1.0]),
        ln([2.0, 1.0], [-2.0 + p, 1.0]),
        arc([-2.0 + p, 1.0 - p], [-2.0 + p, 1.0], [-2.0, 1.0 - p], true),
        ln([-2.0, 1.0 - p], [-2.0, p]),
        arc([-2.0 + p, p], [-2.0, p], [-2.0 + p, 0.0], true),
    ];
    let (b, _) = make(&[bar], &rounded_rectangle(40.0, 20.0, r));
    assert_closed(&b, 0, 2);
    let spandrel = (1.0 - PI / 4.0) * p * p;
    let c = p * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    let area = 4.0 - 2.0 * spandrel;
    let moment = -2.0 * spandrel * (-2.0 + c);
    let perimeter = 10.0 - 4.0 * p + PI * p;
    let outline = 2.0 - 2.0 * (1.0 - 2.0 * p)
        + 2.0 * (4.0 - p) * (0.5 * p)
        + 2.0 * ((-2.0 + p) * PI * p / 2.0 - p * p);
    let lines = 2.0 * 36.0 + 2.0 * 16.0;
    assert_mass(
        &b,
        [
            area * lines + TAU * (r * area - moment),
            perimeter * lines + TAU * (r * perimeter - outline),
        ],
        "rounded bar",
    );
}

/// A `6 x 1` bar round the circle of radius 3 through its centre, whole and in two halves:
/// the solid cylinder of radius 6 and height 1. The halves are one arc about one axis, so
/// they are swept as the whole turn is (the pin's arc route, `sweep_placed` reads them with
/// `path_as_arc` and sweeps the one rotational sweep it sweeps along the whole circle,
/// PF4612): the same 3 faces, each wall named by both halves.
#[test]
fn a_bar_across_a_circle_path_through_its_centre_is_a_cylinder() {
    let r = 3.0;
    let half = |from: Point3| Piece::Arc {
        centre: p3(r, 0.0, 0.0),
        axis: unit(0.0, 1.0, 0.0),
        start: from,
        angle: PI,
    };
    let whole = [Piece::Arc {
        centre: p3(r, 0.0, 0.0),
        axis: unit(0.0, 1.0, 0.0),
        start: Point3::ORIGIN,
        angle: TAU,
    }];
    let halves = [half(Point3::ORIGIN), half(p3(2.0 * r, 0.0, 0.0))];
    for (name, pieces) in [("whole", &whole[..]), ("halves", &halves[..])] {
        let (b, f) = make(&[across(r, 1.0)], pieces);
        assert_closed(&b, 2, 2);
        assert_eq!(b.faces().len(), 3, "{name}");
        assert_eq!(f.walls.len(), pieces.len(), "{name}");
        assert!(f.walls.iter().all(|w| *w == f.walls[0]), "{name}");
        assert_eq!(kinds(&b, &f.walls[0][0])[1], "on axis", "{name}");
        let volume = TAU * 2.0 * r * r;
        assert_mass(&b, [volume, 2.0 * PI * 4.0 * r * r + TAU * 2.0 * r], name);
    }
}

/// The equilateral triangle of sides 10 with corners of radius 2, the bar's inner edge on
/// the centres: `2 r 3 s + 2 pi (2 r^2)`.
#[test]
fn a_bar_round_a_rounded_triangle_on_its_centres_is_a_solid() {
    let (s, r) = (10.0, 2.0);
    let (b, _) = make(&[across(r, 1.0)], &rounded_polygon(3, s, r));
    assert_closed(&b, 0, 2);
    let length = 3.0 * s + TAU * r;
    assert_mass(
        &b,
        [
            2.0 * r * 3.0 * s + TAU * 2.0 * r * r,
            2.0 * (2.0 * r + 1.0) * length,
        ],
        "triangle",
    );
}

/// The bar with a `2 x 0.5` hole about its middle: the hole keeps off the axis and lines a
/// hollow of its own; volume `3 L`.
#[test]
fn a_ring_on_the_corner_centres_keeps_its_hollow() {
    let length = rounded_rectangle_length(40.0, 20.0, 2.0);
    let hole = polygon(&[[-1.0, 0.25], [-1.0, 0.75], [1.0, 0.75], [1.0, 0.25]]);
    let (b, _) = make(
        &[across(2.0, 1.0), hole],
        &rounded_rectangle(40.0, 20.0, 2.0),
    );
    assert_closed(&b, 0, 4);
    assert_mass(&b, [3.0 * length, (10.0 + 5.0) * length], "ring");
}

/// #23517: the inner edge `delta` inside the corner centres, within the pin's corner band
/// `zone_for_size(2) √2` or just past it, and on them: a solid with the true offset's
/// volume `2 w (104 + 4 pi)` (the walls are not moved onto the centres).
#[test]
fn a_bar_within_tolerance_of_the_corner_centres_keeps_its_offset() {
    let pieces = rounded_rectangle(40.0, 20.0, 2.0);
    let length = rounded_rectangle_length(40.0, 20.0, 2.0);
    let mut failed = Vec::new();
    for delta in [1e-6, 1e-9, 0.0, 0.5, 6e-6, 8e-6, 9e-6, 1e-5, 1.2e-5, 1.5e-5] {
        let w = 2.0 - delta;
        match sweep(
            &region(&[across(w, 1.0)]),
            &plain(),
            &path(&pieces),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        ) {
            Ok(m) => {
                let bad = violations(&m.body.edit(), Tolerance::default());
                let got = measure_to(&m.body, 1e-9).map(|m| m.volume);
                let want = 2.0 * w * length;
                if !bad.is_empty()
                    || got
                        .as_ref()
                        .map_or(true, |g| (g - want).abs() > 1e-9 * want)
                {
                    failed.push(format!("delta {delta}: {got:?} vs {want}, {bad:?}"));
                }
            }
            Err(e) => failed.push(format!("delta {delta}: {e}")),
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The same at a thousandth of the size, the inner edge 1e-5 inside: below the size's
/// corner band, so refused by name or built true.
#[test]
fn a_small_bar_near_its_corner_centres_is_built_true_or_refused_by_name() {
    let s = 1e-3;
    let pieces = rounded_rectangle(40.0 * s, 20.0 * s, 2.0 * s);
    let w = 2.0 * s - 1e-5;
    match sweep(
        &region(&[across(w, s)]),
        &plain(),
        &path(&pieces),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    ) {
        Ok(m) => {
            assert_closed(&m.body, 0, 2);
            let want = 2.0 * w * s * rounded_rectangle_length(40.0 * s, 20.0 * s, 2.0 * s);
            assert_volume(&m.body, want, "small");
        }
        Err(e) => assert!(
            matches!(e, MakeError::Refused(Refusal::TightArc { .. })),
            "{e:?}"
        ),
    }
}

/// An open path, a line, a corner and a line, the inner edge `delta` inside the corner's
/// centre: built with the Pappus volume `2 w (36 + pi + 16)`, caps and all.
#[test]
fn an_open_bar_near_its_corner_centre_keeps_its_offset() {
    let pieces = bent(36.0, 2.0, 16.0);
    for delta in [1e-6, 6e-6, 1e-5, 1.5e-5] {
        let w = 2.0 - delta;
        let m = sweep(
            &region(&[across(w, 1.0)]),
            &plain(),
            &path(&pieces),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap_or_else(|e| panic!("delta {delta}: {e}"));
        assert_closed(&m.body, 2, 2);
        assert_volume(
            &m.body,
            2.0 * w * (36.0 + PI + 16.0),
            &format!("delta {delta}"),
        );
    }
}

/// The inner edge 1e-3 and 1e-4 inside the corner centres: walls of radius `delta` round
/// each corner, measured to 1e-12 (they stopped the integration's step control before
/// 88 PF38). Pappus's volume `2 w L`.
#[test]
fn a_bar_near_its_corner_centres_measures_to_the_finest_accuracy() {
    let pieces = rounded_rectangle(40.0, 20.0, 2.0);
    let length = rounded_rectangle_length(40.0, 20.0, 2.0);
    for delta in [1e-3, 1e-4] {
        let w = 2.0 - delta;
        let m = sweep(
            &region(&[across(w, 1.0)]),
            &plain(),
            &path(&pieces),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap_or_else(|e| panic!("delta {delta}: {e}"));
        assert_closed(&m.body, 0, 2);
        let got = measure(&m.body);
        let want = 2.0 * w * length;
        let miss = (got.volume - want).abs();
        assert!(
            miss <= got.error.volume && got.error.volume <= 1e-12 * want,
            "delta {delta}: {} error {:e}, miss {miss:e}",
            got.volume,
            got.error.volume
        );
    }
}

/// PF1804: by shape laws along a smooth open path, a triangle drawn half way up the first line
/// is carried back unchanged to the start and is the start section: the body of the triangle
/// drawn at the start (twisted, and scaled round the bend).
#[test]
fn a_profile_by_laws_drawn_part_way_is_carried_back_to_the_start() {
    let pieces = [
        line(p3(-20.0, -15.0, 0.0), p3(-20.0, 15.0, 0.0)),
        Piece::Arc {
            centre: p3(-15.0, 15.0, 0.0),
            axis: unit(0.0, 0.0, -1.0),
            start: p3(-20.0, 15.0, 0.0),
            angle: FRAC_PI_2,
        },
    ];
    for (what, shape) in [
        (
            "twisted",
            Shape {
                twist: PI / 3.0,
                ..Shape::PLAIN
            },
        ),
        (
            "scaled",
            Shape {
                end_scale: 1.5,
                ..Shape::PLAIN
            },
        ),
    ] {
        let frame = PathFrame::Shaped(shape);
        let want =
            measure_to(&triangle_on_path_at(-15.0, &pieces, &frame).unwrap(), 1e-10).unwrap();
        let body =
            triangle_on_path_at(0.0, &pieces, &frame).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let bad = violations(&body.edit(), within_nets(&body));
        assert!(bad.is_empty(), "{what}: {bad:?}");
        let got = measure_to(&body, 1e-10).unwrap();
        assert!(
            (got.volume - want.volume).abs() <= 1e-9 * want.volume,
            "{what}: {} vs {}",
            got.volume,
            want.volume
        );
    }
}

/// scx's Full check finds nothing and leaves nothing undecided.
fn assert_full(b: &Brep, what: &str) {
    let found =
        scx_check::check(b, &mut PlainCx::new().cx(&doc()), scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
    assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
}

/// scx's Full check finds nothing and leaves undecided at most one thing: the spindle wall's
/// own start and end meridians crossing (`LoopsCross`, for precision or, a hair off the half
/// turn, its budget spent). That is a half turn past a lone bend's axis in a frame far from
/// the origin, whose two meridians leave the pole in one plane a hair apart (PF3541, widened
/// 12-13; read along the wall's normal they are clear in space, but that reading is taken
/// only where the frame across the face bounds the crossings there, and across it their gap
/// is zero to rounding). Read from the build: the face is a surface of revolution; the two
/// edges are distinct curves with the same two ends (the poles, each also the vertex of one of the
/// face's collapsed edges), each bounding that face and one plane cap, the two caps two.
fn assert_full_but_pf3541(b: &Brep, what: &str) {
    let found =
        scx_check::check(b, &mut PlainCx::new().cx(&doc()), scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
    assert!(found.undecided.len() <= 1, "{what}: {:?}", found.undecided);
    for u in &found.undecided {
        let scx_check::Undecided::LoopsCross {
            face,
            a,
            b: other,
            why: scx_check::Why::Precision | scx_check::Why::Ceiling,
            ..
        } = u
        else {
            panic!("{what}: {u:?}");
        };
        assert!(
            meridians_of_a_spindle_wall(b, *face, [*a, *other]),
            "{what}: {u:?}"
        );
    }
}

/// scx's Full check finds nothing and leaves undecided only radial orders cut into the most
/// pieces an edge gets (`RadialOrder`, `Why::Ceiling`), and at a half turn the spindle wall's meridians
/// crossing (PF3541, as [`assert_full_but_pf3541`]): a lone bend's sides past its axis from a quarter
/// turn on in a turned or far frame, which main refused (`CornerJoin`) and PF3544 builds.
/// The order of the two walls about their shared meridian near the pole is the radial
/// pass's to certify (a residual reported with PF3544). Also the walls' pairs by the axis
/// the check's certified crossing test leaves `Unresolved` (`SsiRefused`): the far frame's
/// half turn R100 r5 past by 1.2e-5 and 2e-5, which main refused and the general
/// intersector's search of undecided pairs (`Owed::InteriorStart`) builds at the truth.
fn assert_full_but_radial_exhausted(b: &Brep, what: &str) {
    let found =
        scx_check::check(b, &mut PlainCx::new().cx(&doc()), scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
    for u in &found.undecided {
        match u {
            scx_check::Undecided::RadialOrder {
                why: scx_check::Why::Ceiling,
                ..
            }
            | scx_check::Undecided::SsiRefused {
                cause: scx_ssi::SsiError::Unresolved { .. },
                ..
            } => {}
            // a half turn's spindle meridians, as [`assert_full_but_pf3541`]
            scx_check::Undecided::LoopsCross {
                face,
                a,
                b: other,
                why: scx_check::Why::Precision | scx_check::Why::Ceiling,
                ..
            } => assert!(
                meridians_of_a_spindle_wall(b, *face, [*a, *other]),
                "{what}: {u:?}"
            ),
            _ => panic!("{what}: {u:?}"),
        }
    }
}

/// Whether `edges` are the start and end meridians of the surface of revolution `face`
/// ([`assert_full_but_pf3541`]).
fn meridians_of_a_spindle_wall(b: &Brep, face: FaceId, edges: [EdgeId; 2]) -> bool {
    let Some(f) = b.face(face) else {
        return false;
    };
    let revolution = matches!(f.surface(), Surface::Procedural(p)
        if matches!(p.definition(), scx_surface::Definition::Revolution(_)));
    // the vertices of the face's collapsed edges: its poles
    let poles: Vec<_> = f
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .map(scx_brep::Use::edge)
        .filter(|e| matches!(e.shape(), EdgeShape::Collapsed))
        .map(|e| e.start().id())
        .collect();
    let mut caps = Vec::new();
    for id in edges {
        let Some(e) = b.edge(id) else {
            return false;
        };
        let ends = [e.start().id(), e.end().id()];
        let faces: Vec<FaceId> = e.fins().map(|fin| fin.face).collect();
        let cap = faces.iter().copied().find(|&g| g != face);
        let on_plane = cap
            .and_then(|g| b.face(g))
            .is_some_and(|g| matches!(g.surface(), Surface::Plane(_)));
        if !(matches!(e.shape(), EdgeShape::Curve { .. })
            && ends.iter().all(|v| poles.contains(v))
            && ends[0] != ends[1]
            && faces.len() == 2
            && faces.contains(&face)
            && on_plane)
        {
            return false;
        }
        caps.push(cap);
    }
    revolution && edges[0] != edges[1] && caps[0] != caps[1]
}

/// Both caps named, each a set of plane faces of the body, no face in both.
fn assert_caps(b: &Brep, faces: &SweepFaces, what: &str) {
    assert!(
        !faces.start.is_empty() && !faces.end.is_empty(),
        "{what}: {faces:?}"
    );
    for f in faces.start.iter().chain(&faces.end) {
        assert!(
            matches!(b.face(*f).unwrap().surface(), Surface::Plane(_)),
            "{what}"
        );
    }
    assert!(
        faces.start.iter().all(|f| !faces.end.contains(f)),
        "{what}: {faces:?}"
    );
}

/// bend-review-1 V3d: the two quarters of [`two_bends_in_a_row_a_profile_reaches_past_sweep_by_sides`]
/// with the second's centre `1e-12` off the first's (not coaxial, so the two runs' sides are
/// united). The half turn is `78 pi` as before; the sweep's caps both lie on `z = 0`, the start's
/// left of the far half discs and the end's right of them. The two near sides' caps meet along
/// the axis; each bend's far side joins before the next bend's near side, so they are parted
/// first and never merge into one face named as both caps: each cap is one face, and every
/// face on that plane is one of them.
#[test]
fn two_quarters_off_one_axis_name_distinct_whole_caps() {
    let y = unit(0.0, 1.0, 0.0);
    let pieces = [
        Piece::Arc {
            centre: p3(2.0, 0.0, 0.0),
            axis: y,
            start: Point3::ORIGIN,
            angle: FRAC_PI_2,
        },
        Piece::Arc {
            centre: p3(2.0, 0.0, 1e-12),
            axis: y,
            start: p3(2.0, 0.0, 2.0),
            angle: FRAC_PI_2,
        },
    ];
    let (b, faces) = make(&[square(6.0)], &pieces);
    assert_volume(&b, 78.0 * PI, "two quarters 1e-12 apart");
    assert_full(&b, "two quarters 1e-12 apart");
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
    assert_caps(&b, &faces, "two quarters 1e-12 apart");
    assert!(faces.start.len() == 1 && faces.end.len() == 1, "{faces:?}");
    for f in b.faces() {
        if let Surface::Plane(pl) = f.surface() {
            let o = pl.frame().origin();
            if pl.frame().z().as_vec().z.abs() > 0.5 && o.z.abs() < 1e-9 {
                assert!(
                    faces.start.contains(&f.id()) || faces.end.contains(&f.id()),
                    "{:?}",
                    f.id()
                );
            }
        }
    }
}

/// bend-review-1 V8: a disc crossing the axes of two bends in a row (an S, equal or unequal
/// radii) is refused at the first bend as before (row PF3280): its sides' spindle walls touch
/// where the bends meet, which the union (unequal) and the check (equal) do not yet decide.
#[test]
fn a_disc_round_two_bends_in_a_row_is_refused() {
    let first = Piece::Arc {
        centre: p3(2.0, 0.0, 0.0),
        axis: unit(0.0, 1.0, 0.0),
        start: Point3::ORIGIN,
        angle: FRAC_PI_2,
    };
    for at in [4.0, 4.5] {
        let s = [
            first,
            Piece::Arc {
                centre: p3(2.0, 0.0, at),
                axis: unit(0.0, -1.0, 0.0),
                start: p3(2.0, 0.0, 2.0),
                angle: FRAC_PI_2,
            },
        ];
        let e = refusal(&[vec![circle([0.0, 0.0], 3.0, true)]], &plain(), &s);
        assert!(
            matches!(e, MakeError::Refused(Refusal::TightArc { piece: 0, .. })),
            "{at}: {e:?}"
        );
    }
}

/// bend-review-1 V5c and V9b, built by sides and clean by scx's Full check:
/// - the disc of radius 3 three quarters round an axis 2 from its centre, as three quarters
///   about one axis or as one arc: the near side's first moment about the axis is the disc's,
///   `9 pi x 2`, plus the far segment's ([`refuses_a_tight_arc`]); the far side turns the
///   other way round inside the near side's turn except for its last quarter, so
///   `3 pi / 2 (18 pi + past) + pi / 2 past`;
/// - the 6 x 6 square round two quarters with a stretch of `1e-3` between: six times the area
///   in the `xz` plane, two near quarter discs of radius 5 and the strip `5 L` above, below the
///   two far quarter discs of radius 1 overlapping but for the strip `L`, less twice the
///   quarter disc's strip of width `L`.
///
/// Their pcurves lift up to 1.7e-6 (the disc) and 5e-7 (the strip) off their edges, inside
/// the resolution zone, which the testkit oracle's fixed 1e-7 flags (as it does for the disc
/// round a 3/4 arc between stretches, the route main takes).
#[test]
fn a_disc_three_quarters_round_and_two_quarters_a_step_apart_are_clean() {
    let y = unit(0.0, 1.0, 0.0);
    let c = p3(2.0, 0.0, 0.0);
    let quarter = |centre: Point3, start: Point3| Piece::Arc {
        centre,
        axis: y,
        start,
        angle: FRAC_PI_2,
    };
    let (d, r): (f64, f64) = (2.0, 3.0);
    let h = (r * r - d * d).sqrt();
    let segment = r * r * fmath::acos(d / r) - d * h;
    let past = 2.0 / 3.0 * h * h * h - d * segment;
    let want = 1.5 * PI * (PI * r * r * d + past) + FRAC_PI_2 * past;
    let disc = [vec![circle([0.0, 0.0], 3.0, true)]];
    let three = [
        quarter(c, Point3::ORIGIN),
        quarter(c, p3(2.0, 0.0, 2.0)),
        quarter(c, p3(4.0, 0.0, 0.0)),
    ];
    let one = [Piece::Arc {
        centre: c,
        axis: y,
        start: Point3::ORIGIN,
        angle: 1.5 * PI,
    }];
    for (pieces, what) in [(&three[..], "three quarters"), (&one[..], "one 3/4 arc")] {
        let (b, faces) = make(&disc, pieces);
        assert_volume(&b, want, what);
        assert_full(&b, what);
        assert_caps(&b, &faces, what);
    }
    let l = 1e-3_f64;
    let strip = 0.5 * (l * (1.0 - l * l).sqrt() + fmath::asin(l));
    let area = 12.5 * PI + 5.0 * l + FRAC_PI_2 - 2.0 * strip + l;
    let step = [
        quarter(c, Point3::ORIGIN),
        line(p3(2.0, 0.0, 2.0), p3(2.0 + l, 0.0, 2.0)),
        quarter(p3(2.0 + l, 0.0, 0.0), p3(2.0 + l, 0.0, 2.0)),
    ];
    let (b, faces) = make(&[square(6.0)], &step);
    assert_volume(&b, 6.0 * area, "two quarters a step apart");
    assert_full(&b, "two quarters a step apart");
    assert_caps(&b, &faces, "two quarters a step apart");
}

/// PF3274 and PF3345 (bend-review-1): the 6 x 6 square reaching `e` past (or, `e < 0`, short
/// of) the axis of a lone quarter bend of radius 2 about `+y`. Truth: Pappus side by side,
/// `theta x 3 (r1^2 + sign(r0) r0^2)` over the square's distances from the axis, `r0 = -e`
/// to `r1 = 6 - e`. Under the zone (`1e-5`) the corners there turn in place, on the axis
/// (both caps' planes hold it): the strip past the axis (a wedge `theta x 6 e^2 / 2`) is
/// left out, or the crease short of it filled by the same, so the body is exactly
/// `theta x 3 r1^2`; the sweep warns on each turned vertex and the body records the
/// collapse, its bound covering the wedge. From the zone on nothing is left out (12-10
/// ruling (e)): past the axis by sides (PF3238), short of it as it lies, exactly the
/// truth, with no warning and no record. Exactly at the zone past it (refused by name,
/// `BendCut`, before PF3489) the fin past the axis, a quarter sector of radius `e`, holds no
/// ball wider than `2 e s / (1 + s)` (`s = sin(pi / 4)`, `8.28e-6`): thinner than the
/// resolution at every point, so it is gone (`Removal::Opened`, warned), the body the near
/// side `theta x 3 r1^2` within the record's bound. Every sweep built is Full clean.
#[test]
fn a_square_within_the_band_about_a_lone_bends_axis_is_full_clean() {
    let zone = doc().resolution().zone().mm();
    for e in [
        1e-3, 1e-4, 2e-5, 1.4e-5, 1e-5, 5e-6, 1e-6, 1e-7, 1e-8, 1e-9, 0.0, -1e-9, -1e-8, -1e-7,
        -1e-6, -5e-6, -1e-5, -1.4e-5, -1e-4, -1e-3,
    ] {
        let a = 2.0 + e;
        let sq = polygon(&[[a - 6.0, -3.0], [a, -3.0], [a, 3.0], [a - 6.0, 3.0]]);
        let made = sweep(
            &region(&[sq]),
            &plain(),
            &path(&bent(0.0, 2.0, 0.0)[1..]),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        );
        // exactly at the zone past the axis the profile's strip past it is the resolution's
        // width, but the fin it sweeps is thinner (its largest ball, PF3489): gone
        if e == zone {
            let what = format!("e = {e:e}");
            let m = made.unwrap_or_else(|err| panic!("{what}: {err:?}"));
            let r1 = 6.0 - e;
            let truth = FRAC_PI_2 * 3.0 * (r1 * r1 + e * e);
            assert_recorded(
                &m.body,
                &m.faces,
                truth,
                scx_brep::op::Removal::Opened,
                &what,
            );
            let near = FRAC_PI_2 * 3.0 * r1 * r1;
            let v = measure_to(&m.body, 1e-13).unwrap().volume;
            assert!((v - near).abs() <= 1e-12, "{what}: {v} vs {near}");
            continue;
        }
        let m = made.unwrap_or_else(|err| panic!("e = {e:e}: {err:?}"));
        let (b, faces) = (m.body, m.faces);
        let (r0, r1) = (-e, 6.0 - e);
        let truth = FRAC_PI_2 * 3.0 * (r1 * r1 - r0 * r0.abs());
        let wedge = FRAC_PI_2 * 6.0 * e * e / 2.0;
        let collapsed = e.abs() < zone && e != 0.0;
        let want = if collapsed {
            FRAC_PI_2 * 3.0 * r1 * r1
        } else {
            truth
        };
        let mass = measure_to(&b, 1e-12).unwrap();
        let off = (mass.volume - want).abs();
        assert!(
            off <= mass.error.volume,
            "e = {e:e}: volume {} vs {want} (off {off:e}, measured to {:e})",
            mass.volume,
            mass.error.volume
        );
        let bound: f64 = b.removed().iter().map(|r| r.bound).sum();
        if collapsed {
            assert_eq!(faces.warnings.len(), 2, "e = {e:e}: {:?}", faces.warnings);
            assert_eq!(b.removed().len(), 2, "e = {e:e}");
            assert!(
                wedge <= bound && bound <= 5.0 * wedge,
                "e = {e:e}: {wedge:e} vs {bound:e}"
            );
        } else {
            assert!(faces.warnings.is_empty(), "e = {e:e}: {:?}", faces.warnings);
            assert!(b.removed().is_empty(), "e = {e:e}: {:?}", b.removed());
        }
        let found =
            scx_check::check(&b, &mut PlainCx::new().cx(&doc()), scx_check::Scope::Full).unwrap();
        assert!(found.list.is_empty(), "e = {e:e}: {found:?}");
        assert!(
            found.undecided.is_empty(),
            "e = {e:e}: {:?}",
            found.undecided
        );
        let bad = violations(&b.edit(), Tolerance::default());
        assert!(bad.is_empty(), "e = {e:e}: {bad:?}");
        assert!(
            !faces.start.is_empty() && !faces.end.is_empty(),
            "e = {e:e}"
        );
    }
}

/// A lone arc of `theta` about `+y` through the centre `(rho, 0, 0)`, from the origin.
fn lone_arc(rho: f64, theta: f64) -> Vec<Piece> {
    vec![Piece::Arc {
        centre: p3(rho, 0.0, 0.0),
        axis: unit(0.0, 1.0, 0.0),
        start: Point3::ORIGIN,
        angle: theta,
    }]
}

/// The swept body is Full clean, testkit clean and `truth`, nothing left out.
fn assert_exact(b: &Brep, faces: &SweepFaces, truth: f64, what: &str) {
    assert_full(b, what);
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{what}: {bad:?}");
    assert!(b.removed().is_empty(), "{what}: {:?}", b.removed());
    assert!(faces.warnings.is_empty(), "{what}: {:?}", faces.warnings);
    let mass = measure_to(b, 1e-13).unwrap();
    assert!(
        (mass.volume - truth).abs() <= mass.error.volume + 1e-12 * truth,
        "{what}: {} vs {truth}",
        mass.volume
    );
}

/// The swept body is Full clean, testkit clean, and within its records' bound of `truth`;
/// each record is `how`, and the sweep warns.
fn assert_recorded(
    b: &Brep,
    faces: &SweepFaces,
    truth: f64,
    how: scx_brep::op::Removal,
    what: &str,
) {
    assert_full(b, what);
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{what}: {bad:?}");
    assert!(!b.removed().is_empty(), "{what}: no record");
    assert!(
        b.removed().iter().all(|r| r.how == how),
        "{what}: {:?}",
        b.removed()
    );
    assert_warned_per_record(b, &faces.warnings, what);
    let bound: f64 = b.removed().iter().map(|r| r.bound).sum();
    let mass = measure_to(b, 1e-13).unwrap();
    let off = (mass.volume - truth).abs();
    assert!(
        off <= bound + mass.error.volume,
        "{what}: volume {} vs truth {truth} (off {off:e}, bound {bound:e})",
        mass.volume
    );
}

/// The diameter of the largest ball a sector of radius `e` and angle `theta` holds (`theta` at
/// most a half turn): `2 e s / (1 + s)`, `s = sin(theta / 2)` (PF3489, the 12-12 one measure).
fn sector_ball(e: f64, theta: f64) -> f64 {
    let s = fmath::sin(0.5 * theta);
    2.0 * e * s / (1.0 + s)
}

/// bend-review-3 F1, PF3489: the 6 x 6 square reaching `e` past the axis of a lone bend
/// turning 1 rad: the side past the axis is a fin in the sector of radius `e` and angle 1
/// about the axis, the largest ball it holds `2 e s / (1 + s)` across (`s = sin(1 / 2)`).
/// From the zone to `zone (1 + s) / 2 s` (`1.543e-5`) that is under the zone: the fin is
/// thinner than the resolution at every point, so it is gone (`Removal::Opened`, warned), the
/// body the near side exactly (`theta x 3 (6 - e)^2`), its record's bound covering the fin
/// `theta x 6 e^2 / 2` (Pappus). Before, the fin built and Full found its edges within the
/// zone (`EdgeAlongChain`, `DegenerateEdge`); after bend-band-3 it stood from `zone / sin 1`
/// (`1.188e-5`), measured by the wider slab `e sin 1`. Past `1.543e-5` it stands, exactly the
/// truth. Short of the axis see [`a_square_short_of_a_lone_bends_axis_by_a_thin_wall_is_collapsed`].
#[test]
fn a_fin_past_a_lone_bends_axis_thinner_than_the_resolution_is_gone() {
    for rho in [0.5, 2.0] {
        for e in [
            1.01e-5, 1.05e-5, 1.1e-5, 1.2e-5, 1.5e-5, 1.54e-5, 1.55e-5, 2e-5,
        ] {
            let a = rho + e;
            let sq = polygon(&[[a - 6.0, -3.0], [a, -3.0], [a, 3.0], [a - 6.0, 3.0]]);
            let (b, faces) = make(&[sq], &lone_arc(rho, 1.0));
            let r1 = 6.0 - e;
            let truth = 3.0 * (r1 * r1 + e * e);
            let what = format!("rho {rho} e {e:e}");
            if sector_ball(e, 1.0) < 1e-5 {
                assert_recorded(&b, &faces, truth, scx_brep::op::Removal::Opened, &what);
                let mass = measure_to(&b, 1e-13).unwrap();
                let near = 3.0 * r1 * r1;
                assert!(
                    (mass.volume - near).abs() <= mass.error.volume + 1e-12,
                    "{what}: {} vs {near}",
                    mass.volume
                );
            } else {
                assert_full(&b, &what);
                assert!(b.removed().is_empty(), "{what}");
                let mass = measure_to(&b, 1e-13).unwrap();
                assert!(
                    (mass.volume - truth).abs() <= mass.error.volume + 1e-12,
                    "{what}"
                );
            }
        }
    }
}

/// The lone arc of [`lone_arc`] (radius `rho`, turning `theta`) placed by `frame`, sweeping
/// `loops` drawn in the frame's plane.
fn lone_in(
    frame: &Frame,
    loops: &[Vec<Seg>],
    rho: f64,
    theta: f64,
) -> Result<scx_make::Made<SweepFaces>, MakeError> {
    let w = |p: Point3| frame.to_world(p);
    let arc = Piece::Arc {
        centre: w(p3(rho, 0.0, 0.0)),
        axis: frame.y(),
        start: w(Point3::ORIGIN),
        angle: theta,
    };
    sweep(
        &region(loops),
        frame,
        &path(&[arc]),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
}

/// The plain frame, and the far frame of the PF3569 tests (turned off every axis).
fn plain_and_far() -> [Frame; 2] {
    let far = Frame::new(
        p3(137.0, 251.0, -93.0),
        Vec3::new(-0.3, 0.7, 0.2),
        Vec3::new(1.0, 1.0, 0.0),
    )
    .unwrap();
    [plain(), far]
}

/// PF3464: the 6 x 6 square short of a lone bend's axis by `d`, where the inner wall's arcs
/// (`2 d sin(theta / 2)` across, `d theta` long) are under the zone though the square is not:
/// 1 rad short by 1.01e-5 to 1.04e-5 (chords 9.68e-6 to 9.97e-6), half a radian short by
/// 1.5e-5, 0.3 rad short by 3e-5. The wall between the inner corners is thinner than the
/// resolution at every point (the sector between the axis and it is at most its chord
/// across), so its corners turn on the axis (`Removal::Collapsed`, warned), the body within
/// the records' bound of the truth `theta x 3 ((6 + d)^2 - d^2)`. Main refused `ShortPiece`.
/// Plain and far frames, three radii; past the chord the square builds with no record.
#[test]
fn a_square_short_of_a_lone_bends_axis_by_a_thin_wall_is_collapsed() {
    let cases = [
        (1.0, 1.01e-5, true),
        (1.0, 1.04e-5, true),
        (1.0, 1.1e-5, false),
        (0.5, 1.5e-5, true),
        (0.5, 2.05e-5, false),
        (0.3, 3e-5, true),
    ];
    for (k, frame) in plain_and_far().iter().enumerate() {
        for rho in [0.5, 2.0, 1000.0] {
            for (theta, d, thin) in cases {
                let a = rho - d;
                let sq = polygon(&[[a - 6.0, -3.0], [a, -3.0], [a, 3.0], [a - 6.0, 3.0]]);
                let what = format!("frame {k} rho {rho} theta {theta} short by {d:e}");
                let m =
                    lone_in(frame, &[sq], rho, theta).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let truth = theta * 3.0 * ((6.0 + d) * (6.0 + d) - d * d);
                if thin {
                    let how = scx_brep::op::Removal::Collapsed;
                    assert_recorded(&m.body, &m.faces, truth, how, &what);
                } else {
                    assert_full(&m.body, &what);
                    assert!(m.body.removed().is_empty(), "{what}");
                    let mass = measure_to(&m.body, 1e-13).unwrap();
                    let off = (mass.volume - truth).abs();
                    assert!(off <= mass.error.volume + 1e-11, "{what}: off {off:e}");
                }
            }
        }
    }
}

/// PF3487: the 6 x 6 square past a lone bend's axis by a fin that stands (`e sin(theta)`
/// and, past a quarter turn, `e sin(pi - theta)` at or over the zone): 1 rad by 1.19e-5 and
/// 1.2e-5, half a radian by 2.1e-5, a quarter turn by 1.2e-5, `3 pi / 4` by 1.42e-5. In the
/// far frame these built with a `Full` undecided; Full clean now, testkit clean, no record,
/// the volume the truth `theta x 3 (r1^2 + e^2)`. Radii 0.5 and 2 in the plain and far
/// frames, 1000 in the plain (far, its volume reads 1e-10 off on main as here: rounding).
/// PF3489: all but `3 pi / 4` hold no ball as wide as the zone (`2 e s / (1 + s)`,
/// `s = sin(theta / 2)`), so they are gone (`Removal::Opened`, warned), Full clean, within
/// the record's bound of the truth; the fins past the same edges by a little (1 rad by
/// 1.6e-5, half a radian by 2.6e-5, a quarter turn by 1.25e-5) stand, as above.
#[test]
fn a_standing_fin_past_a_lone_bends_axis_is_full_clean_in_any_frame() {
    let cases = [
        (1.0, 1.19e-5),
        (1.0, 1.2e-5),
        (1.0, 1.6e-5),
        (0.5, 2.1e-5),
        (0.5, 2.6e-5),
        (FRAC_PI_2, 1.2e-5),
        (FRAC_PI_2, 1.25e-5),
        (0.75 * PI, 1.42e-5),
    ];
    for (k, frame) in plain_and_far().iter().enumerate() {
        for rho in [0.5, 2.0, 1000.0]
            .into_iter()
            .take(if k == 0 { 3 } else { 2 })
        {
            for (theta, e) in cases {
                let a = rho + e;
                let sq = polygon(&[[a - 6.0, -3.0], [a, -3.0], [a, 3.0], [a - 6.0, 3.0]]);
                let what = format!("frame {k} rho {rho} theta {theta} past by {e:e}");
                let m =
                    lone_in(frame, &[sq], rho, theta).unwrap_or_else(|x| panic!("{what}: {x:?}"));
                let r1 = 6.0 - e;
                let truth = theta * 3.0 * (r1 * r1 + e * e);
                if sector_ball(e, theta) < 1e-5 {
                    let how = scx_brep::op::Removal::Opened;
                    assert_recorded(&m.body, &m.faces, truth, how, &what);
                    continue;
                }
                assert_full(&m.body, &what);
                let bad = violations(&m.body.edit(), Tolerance::default());
                assert!(bad.is_empty(), "{what}: {bad:?}");
                assert!(m.body.removed().is_empty(), "{what}");
                let mass = measure_to(&m.body, 1e-13).unwrap();
                let off = (mass.volume - truth).abs();
                assert!(off <= mass.error.volume + 1e-11, "{what}: off {off:e}");
            }
        }
    }
}

/// bend-review-3 F2, PF3489: the square reaching `e` past the axis of a lone bend turning
/// `3 pi / 4`. Up to `1.041e-5` the largest ball the fin past the axis holds,
/// `2 e s / (1 + s)` (`s = sin(3 pi / 8)`), is under the zone: the fin is gone
/// (`Removal::Opened`, warned), the body the near side (before PF3489 these closed the
/// crevice below). From there the fin stands, but each of its caps comes within
/// `e sin(pi / 4)` of the near side's cap across the axis. Under the zone that crevice is
/// a gap thinner than the resolution, closed (`Removal::Closed`, warned): the side past the
/// axis turns from the near side's end cap round to its start cap, so the body is the near
/// side and the whole turn of the strip, `theta x 3 r1^2 + (2 pi - theta) x 3 e^2`, within
/// its record of the truth `theta x 3 (r1^2 + e^2)`. Before, the sides' union closed it
/// with no warning, and testkit found `UvGap`, `PcurveOffEdge` and `VertexOffEdge`.
#[test]
fn a_crevice_past_a_lone_bends_axis_thinner_than_the_resolution_is_closed() {
    let theta = 0.75 * PI;
    for rho in [0.5, 2.0] {
        for e in [1.01e-5, 1.04e-5, 1.05e-5, 1.2e-5, 1.4e-5, 2e-5] {
            let a = rho + e;
            let sq = polygon(&[[a - 6.0, -3.0], [a, -3.0], [a, 3.0], [a - 6.0, 3.0]]);
            let (b, faces) = make(&[sq], &lone_arc(rho, theta));
            let r1 = 6.0 - e;
            let truth = theta * 3.0 * (r1 * r1 + e * e);
            let what = format!("rho {rho} e {e:e}");
            let mass = measure_to(&b, 1e-13).unwrap();
            if sector_ball(e, theta) < 1e-5 {
                assert_recorded(&b, &faces, truth, scx_brep::op::Removal::Opened, &what);
                let near = theta * 3.0 * r1 * r1;
                assert!(
                    (mass.volume - near).abs() <= mass.error.volume + 1e-12,
                    "{what}: {} vs {near}",
                    mass.volume
                );
            } else if e * fmath::sin(0.25 * PI) < 1e-5 {
                assert_recorded(&b, &faces, truth, scx_brep::op::Removal::Closed, &what);
                let closed = theta * 3.0 * r1 * r1 + (TAU - theta) * 3.0 * e * e;
                assert!(
                    (mass.volume - closed).abs() <= mass.error.volume + 1e-12,
                    "{what}: {} vs {closed}",
                    mass.volume
                );
            } else {
                assert_full(&b, &what);
                assert!(b.removed().is_empty(), "{what}");
                assert!(
                    (mass.volume - truth).abs() <= mass.error.volume + 1e-12,
                    "{what}"
                );
            }
            assert!(!faces.start.is_empty() && !faces.end.is_empty(), "{what}");
        }
    }
}

/// PF3489: the 6 x 6 square reaching `e` past the axis of a lone quarter bend, in the plain
/// frame and a far one (rotated, a thousand or so off the origin). The fin past the axis lies
/// in a quarter sector of radius `e`; the largest ball it holds is `2 e s / (1 + s)` across
/// (`s = sin(pi / 4)`), under the zone up to `zone (1 + s) / 2 s` (`1.207e-5`): gone
/// (`Removal::Opened`, warned), the body the near side (`pi / 2 x 3 (6 - e)^2`) within the
/// record's bound of the truth. Measured by the slab `e sin(pi / 2) = e` these stood from the
/// zone. Past it the fin stands, the body the truth. The far frame's bend axis is read off two
/// placed points, so it is square to the section's sides only to their rounding: each side turned
/// records that (`Collapsed`, under 1e-8 mm3, PF7446), beside the fin.
#[test]
fn a_fin_past_a_lone_quarter_bends_axis_under_the_zone_by_its_ball_is_gone() {
    let far = Frame::new(
        p3(1234.5, -2345.25, 987.125),
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(1.0, 1.0, 0.25),
    )
    .unwrap();
    let theta = FRAC_PI_2;
    for frame in [plain(), far] {
        let w = |q: Point3| frame.to_world(q);
        let v = |d: Vec3| {
            (w(Point3::ORIGIN + d) - w(Point3::ORIGIN))
                .normalized()
                .unwrap()
        };
        let at = Frame::new(
            w(Point3::ORIGIN),
            v(Vec3::new(0.0, 0.0, 1.0)).as_vec(),
            v(Vec3::new(1.0, 0.0, 0.0)).as_vec(),
        )
        .unwrap();
        for rho in [0.5, 2.0] {
            let arc = [Piece::Arc {
                centre: w(p3(rho, 0.0, 0.0)),
                axis: v(Vec3::new(0.0, 1.0, 0.0)),
                start: w(Point3::ORIGIN),
                angle: theta,
            }];
            for e in [1.01e-5, 1.1e-5, 1.2e-5, 1.205e-5, 1.21e-5, 1.3e-5] {
                let a = rho + e;
                let sq = polygon(&[[a - 6.0, -3.0], [a, -3.0], [a, 3.0], [a - 6.0, 3.0]]);
                let what = format!("frame {:?} rho {rho} e {e:e}", frame.origin());
                let m = sweep(
                    &region(&[sq]),
                    &at,
                    &path(&arc),
                    &PLAIN,
                    &mut PlainCx::new().cx(&doc()),
                )
                .unwrap_or_else(|err| panic!("{what}: {err:?}"));
                let r1 = 6.0 - e;
                let truth = theta * 3.0 * (r1 * r1 + e * e);
                let standing = sector_ball(e, theta) >= 1e-5;
                let (sides, fins): (Vec<_>, Vec<_>) = (m.body.removed().iter().copied())
                    .partition(|r| r.how == scx_brep::op::Removal::Collapsed);
                assert!(sides.iter().all(|r| r.bound < 1e-8), "{what}: {sides:?}");
                if frame.origin() == Point3::ORIGIN {
                    assert!(sides.is_empty(), "{what}: {sides:?}");
                }
                // a standing fin in the far frame is the check-gap class (PF3487), and at rho
                // 0.5, e 1.21e-5 its volume refuses (`EstimateMissed`, PF4179): not read here
                if standing && frame.origin() != Point3::ORIGIN {
                    assert!(fins.is_empty() && sides.len() <= 4, "{what}: {sides:?}");
                    continue;
                }
                let mass = measure_to(&m.body, 1e-12).unwrap_or_else(|x| panic!("{what}: {x:?}"));
                if standing {
                    assert!(m.body.removed().is_empty(), "{what}");
                    assert!(
                        (mass.volume - truth).abs() <= mass.error.volume + 1e-11,
                        "{what}: {} vs {truth}",
                        mass.volume
                    );
                } else {
                    assert_full(&m.body, &what);
                    let bad = violations(&m.body.edit(), Tolerance::default());
                    assert!(bad.is_empty(), "{what}: {bad:?}");
                    assert!(
                        matches!(fins[..], [r] if r.how == scx_brep::op::Removal::Opened)
                            && sides.len() <= 2,
                        "{what}: {fins:?} {sides:?}"
                    );
                    // the fin's own record holds the fin, whatever the sides' say; and in the far
                    // frame both sides have one
                    assert!(theta * 3.0 * e * e <= fins[0].bound, "{what}: {fins:?}");
                    if frame.origin() != Point3::ORIGIN && rho == 2.0 && e == 1.1e-5 {
                        assert_eq!(sides.len(), 2, "{what}: {sides:?}");
                    }
                    assert_warned_per_record(&m.body, &m.faces.warnings, &what);
                    let off = (mass.volume - truth).abs();
                    // the fin's own record holds it, the sides' only their rounding
                    assert!(
                        off <= mass.removed + mass.error.volume,
                        "{what}: off {off:e} of {:e}",
                        mass.removed
                    );
                    // the near side exactly in the plain frame; in the far one the placement's
                    // rounding moves the volume by about 2e-9 (as for a standing fin there, on
                    // main too), so the record's bound against the truth is what is read
                    let near = theta * 3.0 * r1 * r1;
                    assert!(
                        frame.origin() != Point3::ORIGIN
                            || (mass.volume - near).abs() <= mass.error.volume + 1e-11,
                        "{what}: {} vs {near}",
                        mass.volume
                    );
                }
            }
        }
    }
}

/// The frame of bend-fin-review-1's far rows: turned by 2.1 about `(-2, 1, 2) / 3`, its
/// origin at `(-4321.75, 876.5, 3210.0625)`.
fn review_far() -> Frame {
    let k = [-2.0 / 3.0, 1.0 / 3.0, 2.0 / 3.0];
    let (c, s) = (fmath::cos(2.1), fmath::sin(2.1));
    // Rodrigues: v c + (k x v) s + k (k . v)(1 - c)
    let turn = |v: [f64; 3]| {
        let kxv = [
            k[1] * v[2] - k[2] * v[1],
            k[2] * v[0] - k[0] * v[2],
            k[0] * v[1] - k[1] * v[0],
        ];
        let kv = k[0] * v[0] + k[1] * v[1] + k[2] * v[2];
        let w: [f64; 3] = core::array::from_fn(|i| v[i] * c + kxv[i] * s + k[i] * kv * (1.0 - c));
        Vec3::new(w[0], w[1], w[2])
    };
    Frame::new(
        p3(-4321.75, 876.5, 3210.0625),
        turn([0.0, 0.0, 1.0]),
        turn([1.0, 0.0, 0.0]),
    )
    .unwrap()
}

/// bend-fin-review-1 FIX 1 (PF3489): the 6 x 6 square past a lone bend's axis by `e` whose
/// fin's largest ball, `2 e s / (1 + s)` (`s = sin(theta / 2)`), is the zone times
/// `1 + 1e-12`, `1 + 1e-9` and `1 + 1e-8`, in a far frame. That ball is at the zone, so the fin
/// is not gone; in this frame the placement reads it a hair under the zone, within its
/// rounding, so it is read as before PF3489 (by the slab its sector lies in): it stands (past
/// three quarters the crevice by its caps closed, `Removal::Closed`), Full clean, as on main.
/// The first PF3489 tip removed every one of these (`Removal::Opened`).
#[test]
fn a_fin_whose_ball_is_at_the_zone_in_a_far_frame_is_not_gone() {
    let zone = doc().resolution().zone().mm();
    let frame = review_far();
    for theta in [0.3, 1.3, 0.75 * PI, 2.8] {
        let s = fmath::sin(0.5 * theta);
        let edge = zone * (1.0 + s) / (2.0 * s);
        for rho in [0.5, 7.0] {
            for f in [1e-12, 1e-9, 1e-8] {
                let e = edge * (1.0 + f);
                let a = rho + e;
                let sq = polygon(&[[a - 6.0, -3.0], [a, -3.0], [a, 3.0], [a - 6.0, 3.0]]);
                let what = format!("theta {theta} rho {rho} e {e:e}");
                let m = lone_in(&frame, &[sq], rho, theta)
                    .unwrap_or_else(|err| panic!("{what}: {err:?}"));
                assert!(
                    m.body
                        .removed()
                        .iter()
                        .all(|r| r.how == scx_brep::op::Removal::Closed),
                    "{what}: {:?}",
                    m.body.removed()
                );
                assert_full(&m.body, &what);
            }
        }
    }
}

/// bend-fin-review-1 FIX 2 (PF3489): a lone bend of 1.3 rad, radius 1000, the square past its
/// axis by `e` about the edge `zone (1 + s) / 2 s` where the fin's largest ball is the zone.
/// The placement's rounding about a centre 1000 out is about `1.1e-10`. Within it of the
/// zone (the ball the zone times `1 -+ 1e-6`) the fin is neither provably gone nor provably
/// standing, and is read as before PF3489 (by the slab its sector lies in, wider): it stands,
/// Full clean, nothing removed, Pappus' volume of the whole square (the first PF3489 tip
/// refused these, `BendCut(Undecided)`, where main built them). Under it past the rounding
/// (`1 - 1e-4`) it is gone (`Removal::Opened`, warned), within the record's bound.
#[test]
fn a_fin_within_the_rounding_of_the_zone_by_its_ball_is_read_by_its_slab() {
    let zone = doc().resolution().zone().mm();
    let (theta, rho) = (1.3, 1000.0);
    let s = fmath::sin(0.5 * theta);
    let edge = zone * (1.0 + s) / (2.0 * s);
    for f in [-1e-4, -1e-6, 1e-6] {
        let e = edge * (1.0 + f);
        let a = rho + e;
        let sq = polygon(&[[a - 6.0, -3.0], [a, -3.0], [a, 3.0], [a - 6.0, 3.0]]);
        let what = format!("e {e:e}");
        let (b, faces) = make(&[sq], &lone_arc(rho, theta));
        let e = a - rho;
        let r1 = 6.0 - e;
        let truth = theta * 3.0 * (r1 * r1 + e * e);
        if f < -1e-5 {
            assert_recorded(&b, &faces, truth, scx_brep::op::Removal::Opened, &what);
        } else {
            assert!(b.removed().is_empty(), "{what}: {:?}", b.removed());
            assert_full(&b, &what);
            let mass = measure_to(&b, 1e-13).unwrap();
            assert!(
                (mass.volume - truth).abs() <= mass.error.volume + 1e-9,
                "{what}: {} vs {truth}",
                mass.volume
            );
        }
    }
}

/// bendband-review-1 FIX 1: an L whose near side reaches only `w` short of a lone bend's axis
/// over its top half (`0 < y < 3`) and `6` over its bottom half, its far side `e` past the
/// axis all along, turned so its crevice is under the zone. Only where both caps stand
/// opposite across the axis is the gap the crevice; past the near side's reach (`w < e` on
/// the top half) the far side's caps face the outside. The near side mirrored across the
/// axis does not cover the far side, so the crevice is not closed by turning the far side
/// round to the near side's caps (that added `(pi - theta)(e^2 - w^2) 3` outside the crevice,
/// and at `3 pi / 4`, `e 1.3e-5`, `w 2e-6` built testkit-dirty): refused by name,
/// `TightArc`, or `BendCut` where the cut itself is undecided. Main built these testkit-dirty
/// (`UvGap`, `VertexOffEdge`) or failed.
#[test]
fn a_crevice_the_near_side_does_not_cover_across_the_axis_is_refused() {
    let rho = 2.0;
    for (theta, e, w) in [
        (0.99 * PI, 2e-4, 1e-4),
        (0.99 * PI, 3e-4, 5e-5),
        (PI - 1e-3, 5e-3, 1e-3),
        (0.75 * PI, 1.3e-5, 2e-6),
        (0.99 * PI, 2e-4, 0.0),
    ] {
        let a = rho + e;
        let p = [
            [rho - 6.0, -3.0],
            [a, -3.0],
            [a, 3.0],
            [rho - w, 3.0],
            [rho - w, 0.0],
            [rho - 6.0, 0.0],
        ];
        let err = refusal(&[polygon(&p)], &plain(), &lone_arc(rho, theta));
        // the 3 pi / 4 fin's own points stand within the zone of a cap's plane: the cut
        // leaves it undecided before the crevice is read (`Fin::of`)
        let ok = if e < 1e-4 {
            matches!(err, MakeError::Unsupported(Unsupported::BendCut(_)))
        } else {
            matches!(err, MakeError::Refused(Refusal::TightArc { .. }))
        };
        assert!(ok, "theta {theta} e {e:e} w {w:e}: {err:?}");
    }
}

/// `theta` times the integral of the distance from the line `x = rho` over the polygon `p`
/// (Pappus, each side of the line clipped on its own: the volume `p` sweeps turning
/// `theta` about that line, each side its own way round).
fn pappus(p: &[[f64; 2]], rho: f64, theta: f64) -> f64 {
    let clip = |left: bool| -> Vec<[f64; 2]> {
        let inside = |q: [f64; 2]| if left { q[0] <= rho } else { q[0] >= rho };
        let mut out = Vec::new();
        for i in 0..p.len() {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            if inside(a) {
                out.push(a);
            }
            if inside(a) != inside(b) {
                let t = (rho - a[0]) / (b[0] - a[0]);
                out.push([rho, a[1] + t * (b[1] - a[1])]);
            }
        }
        out
    };
    // the polygon's area and first moment about `x = rho`
    let moment = |q: &[[f64; 2]]| -> f64 {
        let mut m = 0.0;
        for i in 0..q.len() {
            let (a, b) = (q[i], q[(i + 1) % q.len()]);
            let c = a[0] * b[1] - b[0] * a[1];
            m += ((a[0] + b[0]) / 6.0 - rho / 2.0) * c;
        }
        m
    };
    let (l, r) = (clip(true), clip(false));
    theta * (moment(&r) - moment(&l))
}

/// bend-review-3 F3: a tip whose edges run almost along the axis's normal (6 long, 0.05 or
/// 0.005 off it at their far ends) reaching `1.2e-5` past a lone quarter bend's axis: its two
/// crossings of the axis are `2e-7` (or `2e-8`) apart, one place at the resolution, so the
/// cut keeps nothing past it and its crossing stands on the axis, as if the tip were moved
/// square onto it. The slivers that leaves out, under `1e-7` thick, are recorded
/// (`Removal::Collapsed`, bound `theta R l x |sin a|` for each edge, covering the truth's
/// loss) and warned. Before, the body lost `1.9e-6` (`1.9e-7`) with no record.
#[test]
fn a_tip_past_a_lone_bends_axis_its_crossings_one_place_is_recorded() {
    let (rho, e, l) = (2.0, 1.2e-5, 6.0);
    for w in [0.05, 0.005] {
        let a = rho + e;
        let p = [
            [a - l, -w],
            [a, 0.0],
            [a - l, w],
            [a - l - 4.0, w],
            [a - l - 4.0, -w],
        ];
        let (b, faces) = make(&[polygon(&p)], &lone_arc(rho, FRAC_PI_2));
        let what = format!("w {w}");
        let truth = pappus(&p, rho, FRAC_PI_2);
        assert_recorded(&b, &faces, truth, scx_brep::op::Removal::Collapsed, &what);
        let mut moved = p;
        moved[1][0] = rho;
        let want = pappus(&moved, rho, FRAC_PI_2);
        let mass = measure_to(&b, 1e-13).unwrap();
        assert!(
            (mass.volume - want).abs() <= mass.error.volume + 1e-12,
            "{what}: {} vs {want}",
            mass.volume
        );
    }
}

/// PF3488: a 53-degree tip (edges 6 long, 3 off the axis's normal at their far ends)
/// reaching `e` past a lone bend's axis, `e` 1.2e-5 and 1.4e-5: its crossings of the axis
/// are `e` apart, over the zone, but the triangle past the axis is `0.62 e` across at its
/// widest (its inscribed circle), under the zone, and so is its sweep (every meridian
/// section of it is the triangle): gone (`Removal::Opened`, warned), the body exactly the
/// near side's, its lines kept to the axis. Main refused `BendCut(Undecided)`: the cut along
/// the axis cannot tell the tip's sides, within the zone of it, from it. A quarter turn,
/// 1 rad and `3 pi / 4`, plain and far frames.
#[test]
fn a_tip_past_a_lone_bends_axis_thinner_than_the_resolution_is_gone() {
    let (rho, l, w) = (2.0, 6.0, 3.0);
    for (k, frame) in plain_and_far().iter().enumerate() {
        for theta in [FRAC_PI_2, 1.0, 0.75 * PI] {
            for e in [1.2e-5, 1.4e-5] {
                let a = rho + e;
                let p = [
                    [a - l, -w],
                    [a, 0.0],
                    [a - l, w],
                    [a - l - 4.0, w],
                    [a - l - 4.0, -w],
                ];
                let what = format!("frame {k} theta {theta} e {e:e}");
                let m = lone_in(frame, &[polygon(&p)], rho, theta)
                    .unwrap_or_else(|x| panic!("{what}: {x:?}"));
                let truth = pappus(&p, rho, theta);
                let how = scx_brep::op::Removal::Opened;
                assert_recorded(&m.body, &m.faces, truth, how, &what);
                let y = w * e / l;
                let mut near = p.to_vec();
                near.splice(1..2, [[rho, -y], [rho, y]]);
                let want = pappus(&near, rho, theta);
                let mass = measure_to(&m.body, 1e-13).unwrap();
                let off = (mass.volume - want).abs();
                assert!(off <= mass.error.volume + 1e-11, "{what}: off {off:e}");
            }
        }
    }
}

/// The plain frame, one turned off every axis at the origin, the far frame of the PF3569
/// tests, and one turned 2.1 rad about the same axis 1.2e4 from the origin: the frames
/// bend-tip-review-1 found the lone bend's apex walls fail in (each in some, never all).
fn four_frames() -> [Frame; 4] {
    let n = 14.0_f64.sqrt();
    let k = Vec3::new(1.0 / n, 2.0 / n, 3.0 / n);
    let turned = |angle: f64, at: Point3| {
        let (s, c) = fmath::sin_cos(angle);
        let r = |v: Vec3| v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c));
        Frame::new(at, r(Vec3::new(0.0, 0.0, 1.0)), r(Vec3::new(1.0, 0.0, 0.0))).unwrap()
    };
    let [plain, far] = plain_and_far();
    let rot = turned(0.7, Point3::ORIGIN);
    let far8k = turned(2.1, p3(8123.5, -5345.25, 6987.125));
    [plain, rot, far, far8k]
}

/// PF3464, PF4130: a dart pointing at a lone bend's axis, its edges `phi` off the axis's
/// normal, its apex short of the axis by `e` under `zone / (2 sin(theta / 2))` (its inner
/// edge, an arc of radius `e` over the turn, under the zone across) and `e sin(phi)` (the
/// sliver each edge moves by) under the zone: the apex turns on the axis
/// (`Removal::Collapsed`, warned), each edge's wall the cone from there to its far end, the
/// body within the record's bound of the truth. Main refused these `ShortPiece` from the zone
/// on and gave `Defect(Pcurve(NeedsFit))` under it (PF4130): the walls were the cones of the
/// profile's edges, which pass the turned apex by `e`. Also the dart's apex on the axis
/// exactly (the pin's #24715), Full clean in every frame; in the plain and turned frames the
/// pcurve writer read the cone's apex, 1e-14 off its axis by rounding, as a place beside it
/// (`Defect(Pcurve(PoleNeedsEdge))`). Four frames, turns 0.1 and 0.3.
#[test]
fn a_dart_short_of_a_lone_bends_axis_by_a_thin_wall_is_collapsed_in_any_frame() {
    let (rho, zone) = (2.0, 1e-5);
    for (k, frame) in four_frames().iter().enumerate() {
        for theta in [0.1_f64, 0.3] {
            let short = zone / (2.0 * fmath::sin(0.5 * theta));
            for phi in [10.0_f64, 30.0, 60.0] {
                let phi = phi.to_radians();
                let h = 3.0 / fmath::tan(phi);
                for f in [0.0, 0.5, 0.9, 1.5, 3.0] {
                    let e = f * zone;
                    if e >= short || e * fmath::sin(phi) >= zone {
                        continue;
                    }
                    let a = rho - e;
                    let p = [
                        [a, 0.0],
                        [a - h, 3.0],
                        [a - h - 6.0, 3.0],
                        [a - h - 6.0, -3.0],
                        [a - h, -3.0],
                    ];
                    let what = format!("frame {k} theta {theta} phi {phi} short by {e:e}");
                    let m = lone_in(frame, &[polygon(&p)], rho, theta)
                        .unwrap_or_else(|x| panic!("{what}: {x:?}"));
                    let truth = pappus(&p, rho, theta);
                    if e == 0.0 {
                        assert_full(&m.body, &what);
                        let bound: f64 = m.body.removed().iter().map(|r| r.bound).sum();
                        let mass = measure_to(&m.body, 1e-13).unwrap();
                        let off = (mass.volume - truth).abs();
                        assert!(
                            off <= bound + mass.error.volume + 1e-10,
                            "{what}: off {off:e}"
                        );
                    } else {
                        let how = scx_brep::op::Removal::Collapsed;
                        assert_recorded(&m.body, &m.faces, truth, how, &what);
                    }
                }
            }
        }
    }
}

/// PF3861: a triangle and a kite whose apex is short of a lone bend's axis by the zone to
/// 1.01 zones, turned 1 rad: the apex's inner edge, an arc of radius `e` over the turn, is
/// `2 e sin(1 / 2)` (0.96 e) across, under the zone, and each line ending there moves by a
/// sliver `e sin(phi)` thick (0.45 e and 0.71 e), under it too, so the apex turns on the
/// axis (`Removal::Collapsed`, warned: 12-12, thinner than the resolution is gone), the
/// body within the record's bound of the truth. A circle as near keeps its exact ring
/// torus (no vertex there). Main refused all of these `ShortPiece` on 12-06; PF3464's band
/// (`lone_short`) builds them. The pin builds the three shapes here (its own check refuses
/// the triangle at 1.01 and 1.005 zones and the circle at 1.01 and 1.005), the kite
/// exactly. Plain and far frames (the far frame reads the circle at the zone exactly as
/// within the band by rounding, so that one case is left out there).
#[test]
fn a_triangle_or_kite_apex_the_zone_short_of_a_one_radian_lone_bend_is_collapsed() {
    let (rho, theta, zone) = (2.0, 1.0, 1e-5);
    for (f, frame) in plain_and_far().iter().enumerate() {
        for k in [1.0, 1.001, 1.005, 1.01] {
            let a = rho - k * zone;
            let tri = [[a - 6.0, -3.0], [a, 0.0], [a - 6.0, 3.0]];
            let kite = [[a - 6.0, 0.0], [a - 3.0, -3.0], [a, 0.0], [a - 3.0, 3.0]];
            for (name, p) in [("triangle", &tri[..]), ("kite", &kite[..])] {
                let what = format!("frame {f}, {name} {k} zones short");
                let m = lone_in(frame, &[polygon(p)], rho, theta)
                    .unwrap_or_else(|x| panic!("{what}: {x:?}"));
                let how = scx_brep::op::Removal::Collapsed;
                assert_recorded(&m.body, &m.faces, pappus(p, rho, theta), how, &what);
            }
            // the far frame reads a circle at the zone exactly as within the band by
            // rounding (the knife-edge): its wall is then the horn torus, recorded and warned
            if f > 0 && k == 1.0 {
                continue;
            }
            let what = format!("frame {f}, circle {k} zones short");
            let c = a - 3.0;
            let m = lone_in(frame, &[vec![circle([c, 0.0], 3.0, true)]], rho, theta)
                .unwrap_or_else(|x| panic!("{what}: {x:?}"));
            assert_full(&m.body, &what);
            let bad = violations(&m.body.edit(), Tolerance::default());
            assert!(bad.is_empty(), "{what}: {bad:?}");
            assert!(
                m.body.removed().is_empty() && m.faces.warnings.is_empty(),
                "{what}"
            );
            let truth = theta * 9.0 * PI * (rho - c);
            let mass = measure_to(&m.body, 1e-13).unwrap();
            let off = (mass.volume - truth).abs();
            assert!(
                off <= mass.error.volume + 1e-12 * truth,
                "{what}: off {off:e}"
            );
        }
    }
}

/// PF3860 (tier X, beyond the pin): the kite the zone to 1.05 zones short of a lone bend's
/// axis, turned 2.2 rad to 2.7 rad, outside the band, so swept exactly (PF3373: its apex's
/// cone walls are the revolutions of their lines). It builds with no Full finding, testkit
/// clean, nothing removed, the volume Pappus's; Full leaves at most the two caps' edges at
/// the apex undecided (`LoopsCross`, `Why::Precision`). The pin's own check refuses every
/// one of these (`Bad Gap: Edge/Vertex`), so deciding them is beyond the pin; this guards
/// the build (main refused them `DogLeg` before PF3373).
#[test]
fn a_kite_the_zone_short_of_a_lone_bends_axis_past_a_quarter_turn_builds() {
    let (rho, zone) = (2.0, 1e-5);
    for theta in [2.2, 3.0 * FRAC_PI_4, 2.5, 2.7] {
        for k in [1.0, 1.01, 1.02, 1.05] {
            let a = rho - k * zone;
            let kite = [[a - 6.0, 0.0], [a - 3.0, -3.0], [a, 0.0], [a - 3.0, 3.0]];
            let what = format!("kite, turn {theta}, {k} zones short");
            let m = lone_in(&plain(), &[polygon(&kite)], rho, theta)
                .unwrap_or_else(|x| panic!("{what}: {x:?}"));
            let found = scx_check::check(
                &m.body,
                &mut PlainCx::new().cx(&doc()),
                scx_check::Scope::Full,
            )
            .unwrap();
            assert!(found.list.is_empty(), "{what}: {:?}", found.list);
            assert!(found.undecided.len() <= 2, "{what}: {:?}", found.undecided);
            for u in &found.undecided {
                assert!(
                    matches!(
                        u,
                        scx_check::Undecided::LoopsCross {
                            why: scx_check::Why::Precision,
                            ..
                        }
                    ),
                    "{what}: {u:?}"
                );
            }
            assert!(
                violations(&m.body.edit(), Tolerance::default()).is_empty(),
                "{what}"
            );
            assert!(
                m.body.removed().is_empty() && m.faces.warnings.is_empty(),
                "{what}"
            );
            let truth = pappus(&kite, rho, theta);
            let mass = measure_to(&m.body, 1e-13).unwrap();
            let off = (mass.volume - truth).abs();
            assert!(
                off <= mass.error.volume + 1e-12 * truth,
                "{what}: off {off:e}"
            );
        }
    }
}

/// PF3488: tips past a lone bend's axis whose triangle past it is under the zone across (its
/// inscribed circle 0.98 of the zone): a sharp one (half as wide as long over 10, `e`
/// 1.03e-4, its crossings 1.03 zones apart) and a blunt one (`w / l` 1/2, `e` 1.59e-5), and a
/// notch's apex 1.8 zones past the axis of a profile that crosses it. Each is gone
/// (`Removal::Opened`, warned; the notch `Removal::Closed`, its apex reflex: the profile's
/// turn there goes against the loop's sense and the gap fills, PF4195), the body the near
/// side's exactly, in every frame. With the
/// tip gone the near side meets the axis at two apexes of flat cones (half-angles to 87
/// degrees); the pcurve writer read such an apex, up to 5e-12 off its axis by rounding, as a
/// place beside it and refused `Defect(Pcurve(PoleNeedsEdge))` in some frames (main refused
/// all `BendCut(Undecided)`). Turns 0.05 and 0.5.
#[test]
fn a_thin_tip_past_a_lone_bends_axis_is_gone_in_any_frame() {
    let (rho, zone) = (2.0_f64, 1e-5);
    let tip = |t: f64, w: f64| {
        let k = 2.0 * t / (t + fmath::hypot(1.0, t));
        let e = 0.98 * zone / k;
        let (a, l) = (rho + e, w / t);
        let p = vec![
            [a - l, -w],
            [a, 0.0],
            [a - l, w],
            [a - l - 4.0, w],
            [a - l - 4.0, -w],
        ];
        let y = w * e / l;
        let mut near = p.clone();
        near.splice(1..2, [[rho, -y], [rho, y]]);
        (p, near)
    };
    let e = 1.8 * zone;
    let notch = vec![
        [rho - 6.0, -3.0],
        [rho + 2.0, -3.0],
        [rho + 2.0, 3.0],
        [rho - 6.0, 3.0],
        [rho - 6.0, 2.0],
        [rho + e, 0.0],
        [rho - 6.0, -2.0],
    ];
    // each case with its record's kind: a tip is opened, a notch (a reflex apex) is closed
    let how = [
        scx_brep::op::Removal::Opened,
        scx_brep::op::Removal::Opened,
        scx_brep::op::Removal::Closed,
    ];
    let cases = [tip(0.05, 0.3), tip(0.5, 3.0), (notch.clone(), notch)];
    // the kind goes with the turn against the loop's sense, not with the frame or the way the
    // loop is drawn: each case as drawn, its loop reversed, mirrored across the path's plane
    // (`y` to `-y`), and mirrored and reversed (PF4195)
    let flip = |p: &[[f64; 2]]| -> Vec<[f64; 2]> { p.iter().map(|q| [q[0], -q[1]]).collect() };
    let rev = |p: &[[f64; 2]]| -> Vec<[f64; 2]> { p.iter().rev().copied().collect() };
    for (k, frame) in four_frames().iter().enumerate() {
        for theta in [0.05, 0.5] {
            for (j, (p, near)) in cases.iter().enumerate() {
                let drawn = [
                    ("as drawn", p.clone(), near.clone()),
                    ("reversed", rev(p), rev(near)),
                    ("mirrored", flip(p), flip(near)),
                    ("mirrored and reversed", rev(&flip(p)), rev(&flip(near))),
                ];
                for (way, p, near) in drawn {
                    let what = format!("frame {k} theta {theta} case {j} {way}");
                    let m = lone_in(frame, &[polygon(&p)], rho, theta)
                        .unwrap_or_else(|x| panic!("{what}: {x:?}"));
                    // the sweep's body is the same however the loop is drawn: the truth is
                    // the polygon's swept volume, unsigned
                    let truth = pappus(&p, rho, theta).abs();
                    assert_recorded(&m.body, &m.faces, truth, how[j], &what);
                    if j < 2 {
                        let mass = measure_to(&m.body, 1e-13).unwrap();
                        let off = (mass.volume - pappus(&near, rho, theta).abs()).abs();
                        assert!(off <= mass.error.volume + 1e-10, "{what}: off {off:e}");
                    }
                }
            }
        }
    }
}

/// The 40 x 20 rectangle `x` in `[0, 40]`, `z` in `[0, 20]`, only its corner at `(40, 20)`
/// rounded to radius 2, from the origin heading `+z`.
fn one_round_corner() -> Vec<Piece> {
    vec![
        line(Point3::ORIGIN, p3(0.0, 0.0, 20.0)),
        line(p3(0.0, 0.0, 20.0), p3(38.0, 0.0, 20.0)),
        corner(p3(38.0, 0.0, 18.0), p3(38.0, 0.0, 20.0)),
        line(p3(40.0, 0.0, 18.0), p3(40.0, 0.0, 0.0)),
        line(p3(40.0, 0.0, 0.0), Point3::ORIGIN),
    ]
}

/// `pieces` run the other way (lines and arcs).
fn reversed(pieces: &[Piece]) -> Vec<Piece> {
    pieces
        .iter()
        .rev()
        .map(|p| match *p {
            Piece::Line { from, to } => line(to, from),
            Piece::Arc {
                centre,
                axis,
                start,
                angle,
            } => {
                let (v, a) = (start - centre, axis.as_vec());
                let (c, s) = (fmath::cos(angle), fmath::sin(angle));
                let end = centre + (v * c + a.cross(v) * s + a * (a.dot(v) * (1.0 - c)));
                Piece::Arc {
                    centre,
                    axis: unit(-a.x, -a.y, -a.z),
                    start: end,
                    angle,
                }
            }
            Piece::Helix { .. } => unreachable!("lines and arcs"),
        })
        .collect()
}

/// The frame at the start of `pieces`, along the path there, its `y` axis `+y`: the bar
/// [`across`] lies in the path's plane `y = 0`, its thickness along `+y`, from any start.
fn at_start(pieces: &[Piece]) -> Frame {
    let t = pieces[0].tangents().unwrap().0.as_vec();
    let start = match pieces[0] {
        Piece::Line { from, .. } => from,
        Piece::Arc { start, .. } | Piece::Helix { start, .. } => start,
    };
    Frame::new(start, t, Vec3::new(0.0, 1.0, 0.0).cross(t)).unwrap()
}

/// sweep-review-2 F1 and F2 (PF3072): a bar 3 each side round [`one_round_corner`] reaches
/// past its one bend's centre. A closed path with corners is swept in its smooth runs, cut at
/// every corner and united (SolidCraft's `sweep_from_start` then `cornered`), the run holding
/// the bend swept by sides (its `swept_run`). The frame between the outward offset, its
/// rounded corner of radius 5, and the inward one, sharp: exact and Full-clean from every
/// start (each piece's, and the middle of the left side, which closes smoothly) and both
/// ways round. Before, a start at a sharp corner lost the closing corner's mitre (a 3 x 3
/// notch, 705.635) and a start at the bend crossed its faces (715.635).
#[test]
fn a_closed_path_with_corners_and_a_bend_past_its_centre_is_swept_in_smooth_runs() {
    let w = 3.0_f64;
    let want = (40.0 + 2.0 * w) * (20.0 + 2.0 * w)
        - (1.0 - PI / 4.0) * (2.0 + w) * (2.0 + w)
        - (40.0 - 2.0 * w) * (20.0 - 2.0 * w);
    let mut midline = one_round_corner();
    midline[0] = line(p3(0.0, 0.0, 10.0), p3(0.0, 0.0, 20.0));
    midline.push(line(Point3::ORIGIN, p3(0.0, 0.0, 10.0)));
    for (round, way) in [
        (one_round_corner(), "forward"),
        (reversed(&one_round_corner()), "reversed"),
        (midline.clone(), "split side, forward"),
        (reversed(&midline), "split side, reversed"),
    ] {
        for k in 0..round.len() {
            let mut pieces = round.clone();
            pieces.rotate_left(k);
            let what = format!("{way}, from piece {k}");
            let m = sweep(
                &region(&[across(w, 1.0)]),
                &at_start(&pieces),
                &path(&pieces),
                &PLAIN,
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap();
            assert_volume(&m.body, want, &what);
            assert_full(&m.body, &what);
            assert!(m.faces.start.is_empty() && m.faces.end.is_empty(), "{what}");
            assert_eq!(m.faces.walls.len(), pieces.len(), "{what}");
        }
    }
}

/// The semicircle of radius 2 about `(2, 0, 0)` from the origin to `(4, 0, 0)` on legs of
/// `legs` down, closed by `base` (the points after `(4, 0, -legs)` back to `(0, 0, -legs)`):
/// the D with legs (sweep-review-2 F3). No legs and the straight base: the D (PF3357).
fn d_with_legs(legs: f64, base: &[Point3]) -> Vec<Piece> {
    let semi = Piece::Arc {
        centre: p3(2.0, 0.0, 0.0),
        axis: unit(0.0, 1.0, 0.0),
        start: Point3::ORIGIN,
        angle: PI,
    };
    let (foot_l, foot_r) = (p3(0.0, 0.0, -legs), p3(4.0, 0.0, -legs));
    let mut pieces = Vec::new();
    if legs > 0.0 {
        pieces.push(line(foot_l, Point3::ORIGIN));
    }
    pieces.push(semi);
    if legs > 0.0 {
        pieces.push(line(p3(4.0, 0.0, 0.0), foot_r));
    }
    let mut at = foot_r;
    for &b in base.iter().chain(core::iter::once(&foot_l)) {
        pieces.push(line(at, b));
        at = b;
    }
    pieces
}

/// sweep-review-2 F3 and PF3357: a bar `w` each side (past the bend's centre, `w > 2`) round
/// a closed path whose smooth run holding the bend starts and ends at the two corners of
/// one short piece whose mitres meet inside the section (the base, 4 long, PF3073). The
/// body is the path's convex outline offset `w` with mitred corners, filled: `A + w P + w^2
/// (pi / 2 + sum tan(turn / 2))` over the corners (`A`, `P` the outline's area and
/// perimeter, the bend turning half way). Exact, one shell and Full-clean from every start
/// and both ways round. Before, each run's mitre cutter at one corner took what the run
/// sweeps by the other corner (20.276 short at w 3 for any legs; SolidCraft builds the D
/// 32.684 against 69.270, docs/12 `sweep-bend-at-corner-cut-short`).
#[test]
fn a_closed_path_whose_bend_run_ends_at_both_corners_of_a_short_piece_is_filled() {
    /// (name, path, sum of tan(turn / 2) at the corners, area, perimeter, bars)
    type Case = (String, Vec<Piece>, f64, f64, f64, Vec<f64>);
    let root2 = (2.0_f64).sqrt();
    let cases: Vec<Case> = {
        let mut v = Vec::new();
        for legs in [0.0_f64, 1.0, 6.0] {
            v.push((
                format!("legs {legs}"),
                d_with_legs(legs, &[]),
                2.0,
                2.0 * PI + 4.0 * legs,
                2.0 * PI + 2.0 * legs + 4.0,
                if legs == 0.0 {
                    vec![3.0]
                } else {
                    vec![2.1, 3.0]
                },
            ));
        }
        // the V base: (4, -6) to (2, -8) to (0, -6), corners turning 45, 90 and 45 degrees
        v.push((
            "V base".into(),
            d_with_legs(6.0, &[p3(2.0, 0.0, -8.0)]),
            // tan(pi / 8) = sqrt 2 - 1
            2.0 * (root2 - 1.0) + 1.0,
            2.0 * PI + 24.0 + 4.0,
            2.0 * PI + 12.0 + 4.0 * root2,
            vec![3.0],
        ));
        v
    };
    for (name, d, tans, area, perimeter, ws) in cases {
        for w in ws {
            let want = area + w * perimeter + w * w * (PI / 2.0 + tans);
            for (round, way) in [(d.clone(), "forward"), (reversed(&d), "reversed")] {
                for k in 0..round.len() {
                    let mut pieces = round.clone();
                    pieces.rotate_left(k);
                    let what = format!("{name}, bar {w}, {way}, from piece {k}");
                    let m = sweep(
                        &region(&[across(w, 1.0)]),
                        &at_start(&pieces),
                        &path(&pieces),
                        &PLAIN,
                        &mut PlainCx::new().cx(&doc()),
                    )
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    assert_volume(&m.body, want, &what);
                    assert_full(&m.body, &what);
                    // one solid: its shell and the outside's
                    assert_eq!(m.body.shells().len(), 2, "{what}");
                    assert!(m.faces.start.is_empty() && m.faces.end.is_empty(), "{what}");
                    assert_eq!(m.faces.walls.len(), pieces.len(), "{what}");
                }
            }
        }
    }
}

/// PF3414: the D on legs with a bar wider than its base each side (4.1, 4.5, 6): the two leads
/// of the bend's run come side by side under the base, each cutter reaching the other's outer
/// corner, which no other run holds. Each lead is swept alone and cut by its own cutter, the
/// run ending square at both corners: the filled outline offset with mitred corners,
/// `A + w P + w^2 (pi / 2 + sum tan(turn / 2))`, exact, one solid and Full-clean from every
/// start both ways. Before, refused [`Refusal::TightArc`] at the bend (SolidCraft builds legs 6, bar 4.5
/// 143.602 against 202.866, docs/12 `sweep-bend-at-corner-cut-short`).
#[test]
fn a_bend_run_whose_leads_would_cut_each_others_corners_sweeps_its_leads_alone() {
    let root2 = (2.0_f64).sqrt();
    // (name, path, sum of tan(turn / 2) at the corners, area, perimeter)
    let mut cases = Vec::new();
    for legs in [0.0_f64, 1.0, 6.0] {
        cases.push((
            format!("legs {legs}"),
            d_with_legs(legs, &[]),
            2.0,
            2.0 * PI + 4.0 * legs,
            2.0 * PI + 2.0 * legs + 4.0,
        ));
    }
    cases.push((
        "V base".into(),
        d_with_legs(6.0, &[p3(2.0, 0.0, -8.0)]),
        2.0 * (root2 - 1.0) + 1.0,
        2.0 * PI + 24.0 + 4.0,
        2.0 * PI + 12.0 + 4.0 * root2,
    ));
    for (name, d, tans, area, perimeter) in cases {
        for w in [4.1, 4.5, 6.0] {
            let want = area + w * perimeter + w * w * (PI / 2.0 + tans);
            for (round, way) in [(d.clone(), "forward"), (reversed(&d), "reversed")] {
                for k in 0..round.len() {
                    let mut pieces = round.clone();
                    pieces.rotate_left(k);
                    let what = format!("{name}, bar {w}, {way}, from piece {k}");
                    let m = sweep(
                        &region(&[across(w, 1.0)]),
                        &at_start(&pieces),
                        &path(&pieces),
                        &PLAIN,
                        &mut PlainCx::new().cx(&doc()),
                    )
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    assert_volume(&m.body, want, &what);
                    assert_full(&m.body, &what);
                    assert_eq!(m.body.shells().len(), 2, "{what}");
                    assert!(m.faces.start.is_empty() && m.faces.end.is_empty(), "{what}");
                    assert_eq!(m.faces.walls.len(), pieces.len(), "{what}");
                }
            }
        }
    }
}

/// PF3357's rule on a quarter-circle sector (radius 5, three right corners, every side short
/// for its mitres), a bar past the arc's centre each side (5.5, 6): the sector's outline
/// offset with mitred corners, filled, exact and Full-clean from every start both ways.
#[test]
fn a_sector_with_a_bend_past_its_centre_between_corners_is_filled() {
    let quarter = Piece::Arc {
        centre: Point3::ORIGIN,
        axis: unit(0.0, -1.0, 0.0),
        start: p3(5.0, 0.0, 0.0),
        angle: FRAC_PI_2,
    };
    let d = vec![
        line(Point3::ORIGIN, p3(5.0, 0.0, 0.0)),
        quarter,
        line(p3(0.0, 0.0, 5.0), Point3::ORIGIN),
    ];
    for w in [5.5_f64, 6.0] {
        let want = 25.0 * PI / 4.0 + w * (10.0 + 2.5 * PI) + w * w * (3.0 + PI / 4.0);
        for (round, way) in [(d.clone(), "forward"), (reversed(&d), "reversed")] {
            for k in 0..round.len() {
                let mut pieces = round.clone();
                pieces.rotate_left(k);
                let what = format!("bar {w}, {way}, from piece {k}");
                let m = sweep(
                    &region(&[across(w, 1.0)]),
                    &at_start(&pieces),
                    &path(&pieces),
                    &PLAIN,
                    &mut PlainCx::new().cx(&doc()),
                )
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                assert_volume(&m.body, want, &what);
                assert_full(&m.body, &what);
                assert_eq!(m.body.shells().len(), 2, "{what}");
            }
        }
    }
}

/// sweep-review-3 F2: a closed path started in the middle of a line is split there with no
/// corner, and the split is no end of the line: the slab 10 x 4 with its two top corners
/// rounded to radius 1.5, a bar 1.5 each side, from the middle of its left side either way
/// round. Its left side (2.5 long, its mitre at the sharp corner 1.5 along it) keeps room
/// between its mitres, so no corner of it is cut. Before, that half was counted a line whose
/// mitres meet (PF3073), and the cut runs came out 16.0 short of the 80.137; then the walls
/// refused the half next to the sharp corner (1.25 long) [`Refusal::MitresMeet`] where every
/// start at a piece built. PF4039: the path is swept as from its first corner, the left side
/// whole, so every start builds the swept set, `13 x 7` with its top corners rounded to 3,
/// less the `7 x 1` inside: `66 + 4.5 pi`.
#[test]
fn a_closed_path_split_mid_line_builds_as_from_its_first_corner() {
    let slab = vec![
        line(p3(0.0, 0.0, 1.25), p3(0.0, 0.0, 2.5)),
        corner(p3(1.5, 0.0, 2.5), p3(0.0, 0.0, 2.5)),
        line(p3(1.5, 0.0, 4.0), p3(8.5, 0.0, 4.0)),
        corner(p3(8.5, 0.0, 2.5), p3(8.5, 0.0, 4.0)),
        line(p3(10.0, 0.0, 2.5), p3(10.0, 0.0, 0.0)),
        line(p3(10.0, 0.0, 0.0), Point3::ORIGIN),
        line(Point3::ORIGIN, p3(0.0, 0.0, 1.25)),
    ];
    let want = 66.0 + 4.5 * PI;
    for (round, way) in [(slab.clone(), "forward"), (reversed(&slab), "reversed")] {
        for k in 0..round.len() {
            let mut pieces = round.clone();
            pieces.rotate_left(k);
            let what = format!("{way}, from piece {k}");
            let m = sweep(
                &region(&[across(1.5, 1.0)]),
                &at_start(&pieces),
                &path(&pieces),
                &PLAIN,
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert_volume(&m.body, want, &what);
            assert_full(&m.body, &what);
        }
    }
}

/// sweep-review-3 F1 and PF3414: the D on unequal legs, 1 and 5, closed by the slanted base
/// from `(4, -5)` to `(0, -1)` (corners turning 135 and 45 degrees), a bar past the bend's
/// centre (2.5, 3, 4 each side). The short leg's lead, cut back to its mitre, would reach
/// across the long leg's foot, which only the bend's run holds: each lead is swept alone and
/// cut by its own cutter, so the run keeps the foot. The filled outline offset with mitred
/// corners, `A + w P + w^2 (pi / 2 + sum tan(turn / 2))`, exact, one solid and Full-clean from
/// every start both ways. Before, refused [`Refusal::TightArc`] at the bend (and before that
/// short, 110.743 against 111.696 at bar 3).
#[test]
fn a_bend_run_whose_lead_would_cut_its_own_other_leg_sweeps_its_leads_alone() {
    let mut d = d_with_legs(1.0, &[]);
    // the right leg 5 long, the base slanted back to the left leg's foot
    d[2] = line(p3(4.0, 0.0, 0.0), p3(4.0, 0.0, -5.0));
    d[3] = line(p3(4.0, 0.0, -5.0), p3(0.0, 0.0, -1.0));
    let root2 = (2.0_f64).sqrt();
    // tan(135 / 2 degrees) + tan(45 / 2 degrees) = 2 sqrt 2
    let (tans, area, perimeter) = (2.0 * root2, 2.0 * PI + 12.0, 2.0 * PI + 6.0 + 4.0 * root2);
    for w in [2.5, 3.0, 4.0] {
        let want = area + w * perimeter + w * w * (PI / 2.0 + tans);
        for (round, way) in [(d.clone(), "forward"), (reversed(&d), "reversed")] {
            for k in 0..round.len() {
                let mut pieces = round.clone();
                pieces.rotate_left(k);
                let what = format!("bar {w}, {way}, from piece {k}");
                let m = sweep(
                    &region(&[across(w, 1.0)]),
                    &at_start(&pieces),
                    &path(&pieces),
                    &PLAIN,
                    &mut PlainCx::new().cx(&doc()),
                )
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                assert_volume(&m.body, want, &what);
                assert_full(&m.body, &what);
                assert_eq!(m.body.shells().len(), 2, "{what}");
            }
        }
    }
}

/// Adaptive Simpson of `f` over `[a, b]`: each half refined until its two halves agree with
/// it within `tol` (Richardson's 1/15), at most 40 halvings deep.
fn simpson(f: &dyn Fn(f64) -> f64, a: f64, b: f64, tol: f64) -> f64 {
    fn step(
        f: &dyn Fn(f64) -> f64,
        ab: [f64; 2],
        fs: [f64; 3],
        whole: f64,
        tol: f64,
        depth: u32,
    ) -> f64 {
        let ([a, b], [fa, fm, fb]) = (ab, fs);
        let m = 0.5 * (a + b);
        let (flm, frm) = (f(0.5 * (a + m)), f(0.5 * (m + b)));
        let left = (m - a) / 6.0 * (fa + 4.0 * flm + fm);
        let right = (b - m) / 6.0 * (fm + 4.0 * frm + fb);
        let d = left + right - whole;
        if depth == 0 || d.abs() <= 15.0 * tol {
            return left + right + d / 15.0;
        }
        step(f, [a, m], [fa, flm, fm], left, tol / 2.0, depth - 1)
            + step(f, [m, b], [fm, frm, fb], right, tol / 2.0, depth - 1)
    }
    let fs = [f(a), f(0.5 * (a + b)), f(b)];
    step(
        f,
        [a, b],
        fs,
        (b - a) / 6.0 * (fs[0] + 4.0 * fs[1] + fs[2]),
        tol,
        40,
    )
}

/// The volume of the triangle `[-w, 0], [w, 0], [0, 1.5]` swept by sides round a closed
/// convex path in `y = 0`: the semicircle of radius 2 about `(2, 0, 0)` above `z = 0` and the
/// line pieces `lines` (`(x, z)` ends) below it, whose corners' `tan(turn / 2)` sum to `tans`.
/// At height `y` the section is the bar of half-width `h = w (1 - y / 1.5)`, whose swept area
/// is the outline offset `h` with mitred corners, filled (`A + h P + h^2 (pi / 2 + tans)`),
/// less the region eroded by `h` (the points farther than `h` inside every line and inside
/// the circle of radius `2 - h`, none once `h` passes the inradius, at most 2): integrated by
/// Simpson slices in `z`, then in `h`.
fn swept_triangle_volume(lines: &[([f64; 2], [f64; 2])], tans: f64, w: f64) -> f64 {
    let (mut twice, mut perimeter) = (0.0, 2.0 * PI);
    for &(p, q) in lines {
        twice += p[0] * q[1] - q[0] * p[1];
        perimeter += fmath::hypot(q[0] - p[0], q[1] - p[1]);
    }
    let area = 0.5 * twice.abs() + 2.0 * PI;
    // each line's inward unit normal `n` and offset `c`: inside is `n . p >= c`
    let inner = [2.0, 0.5];
    let planes: Vec<([f64; 2], f64)> = lines
        .iter()
        .map(|&(p, q)| {
            let l = fmath::hypot(q[0] - p[0], q[1] - p[1]);
            let mut n = [(p[1] - q[1]) / l, (q[0] - p[0]) / l];
            if n[0] * (inner[0] - p[0]) + n[1] * (inner[1] - p[1]) < 0.0 {
                n = [-n[0], -n[1]];
            }
            (n, n[0] * p[0] + n[1] * p[1])
        })
        .collect();
    let low = lines
        .iter()
        .map(|l| l.0[1].min(l.1[1]))
        .fold(0.0_f64, f64::min);
    let eroded = |h: f64| -> f64 {
        let across = |z: f64| -> f64 {
            let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
            for &(n, c) in &planes {
                let c = c + h;
                if n[0] == 0.0 {
                    if n[1] * z < c {
                        return 0.0;
                    }
                } else if n[0] > 0.0 {
                    lo = lo.max((c - n[1] * z) / n[0]);
                } else {
                    hi = hi.min((c - n[1] * z) / n[0]);
                }
            }
            if z > 0.0 {
                let r = 2.0 - h;
                if z >= r {
                    return 0.0;
                }
                let s = (r * r - z * z).sqrt();
                lo = lo.max(2.0 - s);
                hi = hi.min(2.0 + s);
            }
            (hi - lo).max(0.0)
        };
        if h >= 2.0 {
            return 0.0;
        }
        simpson(&across, low, 0.0, 1e-12) + simpson(&across, 0.0, 2.0, 1e-12)
    };
    let slice = |h: f64| area + h * perimeter + h * h * (PI / 2.0 + tans) - eroded(h);
    let top = w.min(2.0);
    let filled = |h: f64| area * h + perimeter * h * h / 2.0 + (PI / 2.0 + tans) * h * h * h / 3.0;
    1.5 / w * (simpson(&slice, 0.0, top, 1e-10) + filled(w) - filled(top))
}

/// sweep-lead-review-1's frame: a turn of 0.7 rad about `(1, 2, 3)` (Rodrigues), then a move
/// by `(10, -20, 30)`. [`turned`] applies it to a path, [`turned_vec`] to a direction.
fn turned_vec(v: Vec3) -> Vec3 {
    let a = Vec3::new(1.0, 2.0, 3.0);
    let a = a * (1.0 / f64::sqrt(a.dot(a)));
    let (c, s) = (fmath::cos(0.7), fmath::sin(0.7));
    v * c + a.cross(v) * s + a * (a.dot(v) * (1.0 - c))
}

/// The point `p` in sweep-lead-review-1's frame ([`turned_vec`]).
fn turned_point(p: Point3) -> Point3 {
    let v = turned_vec(p - Point3::ORIGIN);
    p3(v.x + 10.0, v.y - 20.0, v.z + 30.0)
}

/// `pieces` (lines and arcs) in sweep-lead-review-1's frame, and the frame at its start whose
/// `y` axis is the turned `+y` (the turned [`at_start`]).
fn turned(pieces: &[Piece]) -> (Vec<Piece>, Frame) {
    let moved: Vec<Piece> = pieces
        .iter()
        .map(|p| match *p {
            Piece::Line { from, to } => line(turned_point(from), turned_point(to)),
            Piece::Arc {
                centre,
                axis,
                start,
                angle,
            } => {
                let a = turned_vec(axis.as_vec());
                Piece::Arc {
                    centre: turned_point(centre),
                    axis: unit(a.x, a.y, a.z),
                    start: turned_point(start),
                    angle,
                }
            }
            Piece::Helix { .. } => unreachable!("lines and arcs"),
        })
        .collect();
    let f = at_start(pieces);
    let t = moved[0].tangents().unwrap().0.as_vec();
    let up = turned_vec(Vec3::new(0.0, 1.0, 0.0));
    let frame = Frame::new(turned_point(f.origin()), t, up.cross(t)).unwrap();
    (moved, frame)
}

/// `pieces` (lines and arcs) started at the middle of its first piece.
fn from_middle(pieces: &[Piece]) -> Vec<Piece> {
    let (a, b) = match pieces[0] {
        Piece::Line { from, to } => {
            let m = p3(
                0.5 * (from.x + to.x),
                0.5 * (from.y + to.y),
                0.5 * (from.z + to.z),
            );
            (line(m, to), line(from, m))
        }
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } => {
            let (v, ax) = (start - centre, axis.as_vec());
            let h = 0.5 * angle;
            let (c, s) = (fmath::cos(h), fmath::sin(h));
            let m = centre + (v * c + ax.cross(v) * s + ax * (ax.dot(v) * (1.0 - c)));
            (
                Piece::Arc {
                    centre,
                    axis,
                    start: m,
                    angle: h,
                },
                Piece::Arc {
                    centre,
                    axis,
                    start,
                    angle: h,
                },
            )
        }
        Piece::Helix { .. } => unreachable!("lines and arcs"),
    };
    let mut out = vec![a];
    out.extend_from_slice(&pieces[1..]);
    out.push(b);
    out
}

/// PF4064: the PF3414 route (each lead of a bend run swept alone) with a triangle by sides,
/// `[-w, 0], [w, 0], [0, 1.5]`, so the leads' slanted walls cross each other and the run's
/// inner cone passes its apex. Uniting the parts met an end plane of one leg holding the
/// other part's rim generator past the leg's section: the Boolean took that rim's stretch on
/// the plane's surface for a stretch on the face and failed tracing the face
/// (`CornerJoin(Defect(Trace))`, from 12 to 16 of 16 starts and frames). The D on legs 1 and
/// 6, the V base and the D on unequal legs 1 and 5, bars past the bend's centre, every start
/// and every piece's middle both ways, in place and in sweep-lead-review-1's frame
/// ([`turned`]): the swept points and each lead's mitred fill, exact against
/// [`swept_triangle_volume`] (Simpson slices), one solid, Full-clean from the first piece.
#[test]
fn a_bend_run_swept_by_a_triangle_with_its_leads_alone_unites_them() {
    let root2 = (2.0_f64).sqrt();
    let mut unequal = d_with_legs(1.0, &[]);
    unequal[2] = line(p3(4.0, 0.0, 0.0), p3(4.0, 0.0, -5.0));
    unequal[3] = line(p3(4.0, 0.0, -5.0), p3(0.0, 0.0, -1.0));
    // (name, path, sum of tan(turn / 2) at its corners, bars)
    let cases: [(&str, Vec<Piece>, f64, &[f64]); 4] = [
        ("legs 1", d_with_legs(1.0, &[]), 2.0, &[4.5]),
        ("legs 6", d_with_legs(6.0, &[]), 2.0, &[4.5, 9.0]),
        (
            "V base",
            d_with_legs(6.0, &[p3(2.0, 0.0, -8.0)]),
            2.0 * (root2 - 1.0) + 1.0,
            &[4.5],
        ),
        ("legs 1 and 5", unequal, 2.0 * root2, &[4.5]),
    ];
    for (name, d, tans, bars) in cases {
        let lines: Vec<([f64; 2], [f64; 2])> = d
            .iter()
            .filter_map(|p| match *p {
                Piece::Line { from, to } => Some(([from.x, from.z], [to.x, to.z])),
                _ => None,
            })
            .collect();
        for &w in bars {
            let want = swept_triangle_volume(&lines, tans, w);
            let triangle = region(&[polygon(&[[-w, 0.0], [w, 0.0], [0.0, 1.5]])]);
            for (round, way) in [(d.clone(), "forward"), (reversed(&d), "reversed")] {
                for k in 0..round.len() {
                    let mut pieces = round.clone();
                    pieces.rotate_left(k);
                    let middle = from_middle(&pieces);
                    let (moved, moved_frame) = turned(&pieces);
                    let (moved_middle, moved_middle_frame) = turned(&middle);
                    for (start, ps, frame) in [
                        ("at", &pieces, at_start(&pieces)),
                        ("mid", &middle, at_start(&middle)),
                        ("at, moved", &moved, moved_frame),
                        ("mid, moved", &moved_middle, moved_middle_frame),
                    ] {
                        let what = format!("{name}, bar {w}, {way}, {start} piece {k}");
                        let m = sweep(
                            &triangle,
                            &frame,
                            &path(ps),
                            &PLAIN,
                            &mut PlainCx::new().cx(&doc()),
                        )
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                        assert_volume(&m.body, want, &what);
                        assert_eq!(m.body.shells().len(), 2, "{what}");
                        if k == 0 {
                            assert_full(&m.body, &what);
                        }
                    }
                }
            }
        }
    }
    // the reviewer's figure, D on legs 6, bar 4.5
    let legs6: Vec<([f64; 2], [f64; 2])> = vec![
        ([0.0, -6.0], [0.0, 0.0]),
        ([4.0, 0.0], [4.0, -6.0]),
        ([4.0, -6.0], [0.0, -6.0]),
    ];
    assert!((swept_triangle_volume(&legs6, 2.0, 4.5) - 148.277_466_669).abs() < 1e-8);
}

/// PF4177: the triangle by sides, `[-w, 0], [w, 0], [0, 1.5]`, w = 400, round the D on legs
/// 1 (its base corners 0.0037 rad sharp). Where a leg's end plane cuts the run's base
/// 1.3e-3 from the corner, the side stands 4.7e-6 off the base there: the corner between
/// them is a sliver thinner than the resolution, which the union of the parts wrote as one
/// edge out and straight back and failed tracing (`CornerJoin(Defect(Trace))`, every start
/// both ways, in place and mirrored). It is gone (Brett 12-12): each start both ways, at the
/// piece and from its middle, in place and mirrored across x = 0, exact against
/// [`swept_triangle_volume`], one solid, the sliver recorded removed, Full-clean from the
/// first piece.
#[test]
fn a_bend_run_swept_by_a_wide_triangle_leaves_its_corner_sliver_out() {
    let w = 400.0;
    let d = d_with_legs(1.0, &[]);
    let lines: Vec<([f64; 2], [f64; 2])> = d
        .iter()
        .filter_map(|p| match *p {
            Piece::Line { from, to } => Some(([from.x, from.z], [to.x, to.z])),
            _ => None,
        })
        .collect();
    let want = swept_triangle_volume(&lines, 2.0, w);
    let triangle = region(&[polygon(&[[-w, 0.0], [w, 0.0], [0.0, 1.5]])]);
    for (round, way) in [(d.clone(), "forward"), (reversed(&d), "reversed")] {
        for k in 0..round.len() {
            let mut pieces = round.clone();
            pieces.rotate_left(k);
            let middle = from_middle(&pieces);
            for (start, ps) in [
                ("at", pieces.clone()),
                ("mid", middle.clone()),
                ("at, mirrored", mirrored(&pieces)),
                ("mid, mirrored", mirrored(&middle)),
            ] {
                let what = format!("bar {w}, {way}, {start} piece {k}");
                let m = sweep(
                    &triangle,
                    &at_start(&ps),
                    &path(&ps),
                    &PLAIN,
                    &mut PlainCx::new().cx(&doc()),
                )
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                assert_volume(&m.body, want, &what);
                assert_eq!(m.body.shells().len(), 2, "{what}");
                assert!(
                    m.body
                        .removed()
                        .iter()
                        .any(|r| r.how == scx_brep::op::Removal::Collapsed && r.bound < 1e-9),
                    "{what}: {:?}",
                    m.body.removed()
                );
                if k == 0 {
                    assert_full(&m.body, &what);
                }
            }
        }
    }
}

/// PF4202: the triangle by sides, `[-w, 0], [w, 0], [0, 1.5]`, w = 400, round the D on
/// unequal legs 1 and 5 (U15). Where the long leg's slanted side crosses the short leg's end
/// plane, the crossing leaves the short leg's base at the base corner's 0.00375 rad, 4.7e-6
/// off it (under the resolution) at the vertex 1.3e-3 along. The union of the parts read
/// that crossing's first piece as the base edge: the edge then bounded the end plane, the
/// base twice and the long leg's side, which leaves it in the base's own direction, and
/// the radial order tied (`NonManifold`, 8 of 8 starts forward in place and mirrored; the
/// reversed runs built). Kept as the section it is: each start both ways, at the piece and
/// from its middle, in place and mirrored across x = 0, exact against
/// [`swept_triangle_volume`], one solid, Full-clean from the first piece.
#[test]
fn a_bend_run_on_unequal_legs_swept_by_a_wide_triangle_keeps_its_end_plane_crossing() {
    let w = 400.0;
    let mut d = d_with_legs(1.0, &[]);
    d[2] = line(p3(4.0, 0.0, 0.0), p3(4.0, 0.0, -5.0));
    d[3] = line(p3(4.0, 0.0, -5.0), p3(0.0, 0.0, -1.0));
    let lines: Vec<([f64; 2], [f64; 2])> = d
        .iter()
        .filter_map(|p| match *p {
            Piece::Line { from, to } => Some(([from.x, from.z], [to.x, to.z])),
            _ => None,
        })
        .collect();
    let want = swept_triangle_volume(&lines, 2.0 * (2.0_f64).sqrt(), w);
    let triangle = region(&[polygon(&[[-w, 0.0], [w, 0.0], [0.0, 1.5]])]);
    for (round, way) in [(d.clone(), "forward"), (reversed(&d), "reversed")] {
        for k in 0..round.len() {
            let mut pieces = round.clone();
            pieces.rotate_left(k);
            let middle = from_middle(&pieces);
            for (start, ps) in [
                ("at", pieces.clone()),
                ("mid", middle.clone()),
                ("at, mirrored", mirrored(&pieces)),
                ("mid, mirrored", mirrored(&middle)),
            ] {
                let what = format!("bar {w}, {way}, {start} piece {k}");
                let m = sweep(
                    &triangle,
                    &at_start(&ps),
                    &path(&ps),
                    &PLAIN,
                    &mut PlainCx::new().cx(&doc()),
                )
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                assert_volume(&m.body, want, &what);
                assert_eq!(m.body.shells().len(), 2, "{what}");
                if k == 0 {
                    assert_full(&m.body, &what);
                }
            }
        }
    }
}

/// PF4239: the run of [`a_bend_run_on_unequal_legs_swept_by_a_wide_triangle_keeps_its_end_plane_crossing`]
/// turned 0.31 rad about x (the section's up turned with it). The bend past its axis sweeps
/// a cone nearly flat (half-angle 89.8 degrees), and the long leg's mitre plane, parallel to
/// its axis 0.066 off it, cuts it in a hyperbola never nearer the apex than 5.4. Turned, the
/// hyperbola's pcurve enclosure took the chart of a world box that no longer hugs it, its
/// `v` range some 250 times its own, so the pole check halved to its cap and refused the
/// body (`PoleNotVertex`, 8 of 8 starts reversed) and the boundary's uv test spent its budget
/// beside it (`UvUndecided`, 2 of them once the pole check passed). Each start both ways, at
/// the piece and from its middle: exact against [`swept_triangle_volume`], one solid,
/// Full-clean.
#[test]
fn a_turned_bend_run_on_unequal_legs_swept_by_a_wide_triangle_finishes_clean() {
    let w = 400.0;
    let mut d = d_with_legs(1.0, &[]);
    d[2] = line(p3(4.0, 0.0, 0.0), p3(4.0, 0.0, -5.0));
    d[3] = line(p3(4.0, 0.0, -5.0), p3(0.0, 0.0, -1.0));
    let lines: Vec<([f64; 2], [f64; 2])> = d
        .iter()
        .filter_map(|p| match *p {
            Piece::Line { from, to } => Some(([from.x, from.z], [to.x, to.z])),
            _ => None,
        })
        .collect();
    let want = swept_triangle_volume(&lines, 2.0 * (2.0_f64).sqrt(), w);
    let triangle = region(&[polygon(&[[-w, 0.0], [w, 0.0], [0.0, 1.5]])]);
    let (x, turn) = (Vec3::new(1.0, 0.0, 0.0), 0.31);
    let up = turned_about(p3(0.0, 1.0, 0.0), Point3::ORIGIN, x, turn) - Point3::ORIGIN;
    let turned = |ps: &[Piece]| -> Vec<Piece> {
        let p = |q: Point3| turned_about(q, Point3::ORIGIN, x, turn);
        ps.iter()
            .map(|piece| match *piece {
                Piece::Line { from, to } => line(p(from), p(to)),
                Piece::Arc {
                    centre,
                    axis,
                    start,
                    angle,
                } => {
                    let a = p(Point3::ORIGIN + axis.as_vec()) - Point3::ORIGIN;
                    Piece::Arc {
                        centre: p(centre),
                        axis: unit(a.x, a.y, a.z),
                        start: p(start),
                        angle,
                    }
                }
                Piece::Helix { .. } => unreachable!("lines and arcs"),
            })
            .collect()
    };
    for (round, way) in [(d.clone(), "forward"), (reversed(&d), "reversed")] {
        for k in 0..round.len() {
            let mut pieces = round.clone();
            pieces.rotate_left(k);
            for (start, ps) in [
                ("at", turned(&pieces)),
                ("mid", turned(&from_middle(&pieces))),
            ] {
                let what = format!("bar {w}, turned, {way}, {start} piece {k}");
                let t = ps[0].tangents().unwrap().0.as_vec();
                let from = match ps[0] {
                    Piece::Line { from, .. } => from,
                    Piece::Arc { start, .. } | Piece::Helix { start, .. } => start,
                };
                let m = sweep(
                    &triangle,
                    &Frame::new(from, t, up.cross(t)).unwrap(),
                    &path(&ps),
                    &PLAIN,
                    &mut PlainCx::new().cx(&doc()),
                )
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                // The integrator's bound on the turned, nearly flat cone stays near 3e-3
                // (under 1e-8 of the volume) at any asked accuracy; the value is within 1e-9.
                let mass = measure_to(&m.body, 1e-9).unwrap();
                assert!(
                    (mass.volume - want).abs() <= 1e-9 * want && mass.error.volume <= 1e-8 * want,
                    "{what}: {} (estimated error {}) vs {want}",
                    mass.volume,
                    mass.error.volume
                );
                assert_eq!(m.body.shells().len(), 2, "{what}");
                assert_full(&m.body, &what);
            }
        }
    }
}

/// `pieces` mirrored across the plane x = 0 (an arc's axis reversed with it, so it turns
/// the mirrored way).
fn mirrored(pieces: &[Piece]) -> Vec<Piece> {
    let v = |v: Vec3| Vec3::new(-v.x, v.y, v.z);
    let p = |q: Point3| p3(-q.x, q.y, q.z);
    pieces
        .iter()
        .map(|x| match *x {
            Piece::Line { from, to } => line(p(from), p(to)),
            Piece::Arc {
                centre,
                axis,
                start,
                angle,
            } => {
                let a = v(axis.as_vec()) * -1.0;
                Piece::Arc {
                    centre: p(centre),
                    axis: unit(a.x, a.y, a.z),
                    start: p(start),
                    angle,
                }
            }
            Piece::Helix { .. } => unreachable!("lines and arcs"),
        })
        .collect()
}

/// sweep-review-3 F3: the circular segment, an arc of radius 3 turning 120 degrees closed by
/// its chord, a bar 3 each side (its inner edge on the arc's axis). The chord's mitres meet
/// inside the section (PF3073), and the corner boxes take most of the arc's run, which the
/// chord's run does not hold: the union came apart in two solids (46.497 against the filled
/// 80.567), refused [`Unsupported::CornerWallLost`] at the chord. The inner edge on the axis
/// is now refused before any run is built (sweep-review-5 FIX 1):
/// [`Refusal::TightArc`] at the arc, from every start both ways.
#[test]
fn a_segment_whose_runs_unite_in_two_solids_is_refused() {
    let r = 3.0_f64;
    let phi = 2.0 * PI / 3.0;
    // about +y: (x, z) turned by -phi from (r, 0)
    let end = p3(r * fmath::cos(phi), 0.0, r * fmath::sin(phi));
    let segment = vec![
        Piece::Arc {
            centre: Point3::ORIGIN,
            axis: unit(0.0, -1.0, 0.0),
            start: p3(r, 0.0, 0.0),
            angle: phi,
        },
        line(end, p3(r, 0.0, 0.0)),
    ];
    for (round, way) in [
        (segment.clone(), "forward"),
        (reversed(&segment), "reversed"),
    ] {
        for k in 0..round.len() {
            let mut pieces = round.clone();
            pieces.rotate_left(k);
            let e = refusal(&[across(3.0, 1.0)], &at_start(&pieces), &pieces);
            assert!(
                matches!(e, MakeError::Refused(Refusal::TightArc { .. })),
                "{way}, from piece {k}: {e:?}"
            );
        }
    }
}

/// The closed polygon through `v` (points `(x, z)` of the plane `y = 0`) with its corner at
/// each `v[i]` rounded to radius `r[i]` (0 sharp), from vertex 0's way out.
fn filleted(v: &[[f64; 2]], r: &[f64]) -> Vec<Piece> {
    let n = v.len();
    let sub = |a: [f64; 2], b: [f64; 2]| [a[0] - b[0], a[1] - b[1]];
    let unit2 = |a: [f64; 2]| {
        let l = fmath::hypot(a[0], a[1]);
        [a[0] / l, a[1] / l]
    };
    let at = |a: [f64; 2]| p3(a[0], 0.0, a[1]);
    // by vertex: where the path comes in and goes out, and the rounding arc
    let mut ends = Vec::with_capacity(n);
    for i in 0..n {
        let d1 = unit2(sub(v[i], v[(i + n - 1) % n]));
        let d2 = unit2(sub(v[(i + 1) % n], v[i]));
        if r[i] == 0.0 {
            ends.push((v[i], v[i], None));
            continue;
        }
        let phi = fmath::acos((d1[0] * d2[0] + d1[1] * d2[1]).clamp(-1.0, 1.0));
        let t = r[i] * fmath::tan(0.5 * phi);
        let t1 = [v[i][0] - d1[0] * t, v[i][1] - d1[1] * t];
        let t2 = [v[i][0] + d2[0] * t, v[i][1] + d2[1] * t];
        let s = (d1[0] * d2[1] - d1[1] * d2[0]).signum();
        let c = [t1[0] - d1[1] * s * r[i], t1[1] + d1[0] * s * r[i]];
        // turning from d1 to d2 counter-clockwise in (x, z) is a negative turn about +y
        let arc = Piece::Arc {
            centre: at(c),
            axis: unit(0.0, -s, 0.0),
            start: at(t1),
            angle: phi,
        };
        ends.push((t1, t2, Some(arc)));
    }
    let mut out = Vec::new();
    for i in 0..n {
        let (_, from, _) = ends[i];
        let (to, _, arc) = ends[(i + 1) % n];
        if (from[0] - to[0]).abs() + (from[1] - to[1]).abs() > 1e-12 {
            out.push(line(at(from), at(to)));
        }
        out.extend(arc);
    }
    out
}

/// sweep-review-5 FIX 1: a bar reaching to within the corner band of a bend's axis (2 each
/// side, and 1e-6 either way, under the D's half turn of radius 2), round the D on legs 1 run
/// forward and the V base run back from its second piece, whose legs' mitres meet: the runs
/// that cut and unite the path do not turn an edge on the axis in place (the walls' horn
/// bend), and built it as a degenerate torus (a `Defect`, where main refused `MitresMeet`).
/// Refused [`Refusal::TightArc`] at the bend, up front. (The D on no legs, cut only at its
/// corners next to the arc, is PF3537's, still main's `Defect`.)
#[test]
fn a_bar_reaching_to_a_bends_axis_round_a_closed_path_is_refused() {
    let v = reversed(&d_with_legs(6.0, &[p3(2.0, 0.0, -8.0)]));
    let v = [&v[1..], &v[..1]].concat();
    for (what, pieces) in [
        ("D legs 1, forward", d_with_legs(1.0, &[])),
        ("V base, reversed from piece 1", v),
    ] {
        for w in [2.0 - 1e-6, 2.0, 2.0 + 1e-6] {
            let e = refusal(&[across(w, 1.0)], &at_start(&pieces), &pieces);
            assert!(
                matches!(e, MakeError::Refused(Refusal::TightArc { radius, .. }) if (radius - 2.0).abs() < 1e-12),
                "{what}, bar {w}: {e:?}"
            );
        }
    }
}

/// PF3460: a bar `w` each side round the D on legs 0, 1 and 6, run forward and back. At
/// `w` on the half turn's radius 2 (and 1e-9 either way) the bar's inner edge lies on the
/// arc's axis and the base's two mitres meet on that edge: refused [`Refusal::TightArc`] at
/// the bend, never a `Defect` (sweep-reach-4 saw `Defect(Curve(NotFinite(Direction)))`
/// there). The pin refuses most of these ("not a closed solid") and builds the rest short of
/// the swept set (46.004 for the legs 1, 86.004 for the legs 6, against 49.133 and 89.133).
/// Just inside the band (`w = 1.999`) each builds to the swept set: on legs 6 Pappus's volume,
/// the bar's area times the path's length, `2 w (4 + 2 legs) + 4 pi w` (the mitres keep the
/// straight tube's); on legs 0 and 1 the bar's inner band runs over itself, and the truth is
/// sweep-review-5's polygon union of the swept set (41.108178 and 49.106178, to 4.7e-6).
#[test]
fn a_bar_on_the_d_s_bend_axis_is_refused_and_just_inside_builds() {
    for legs in [0.0, 1.0, 6.0] {
        let d = d_with_legs(legs, &[]);
        for (way, pieces) in [("forward", d.clone()), ("back", reversed(&d))] {
            for w in [2.0 - 1e-9, 2.0, 2.0 + 1e-9] {
                let e = refusal(&[across(w, 1.0)], &at_start(&pieces), &pieces);
                assert!(
                    matches!(e, MakeError::Refused(Refusal::TightArc { radius, .. }) if (radius - 2.0).abs() < 1e-12),
                    "legs {legs} {way}, bar {w}: {e:?}"
                );
            }
            let w = 1.999;
            let m = sweep(
                &region(&[across(w, 1.0)]),
                &at_start(&pieces),
                &path(&pieces),
                &PLAIN,
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap();
            if legs == 6.0 {
                let want = 2.0 * w * (4.0 + 2.0 * legs) + 4.0 * PI * w;
                assert_volume(&m.body, want, &format!("legs {legs} {way}, bar {w}"));
            } else {
                let want = if legs == 0.0 { 41.108_178 } else { 49.106_178 };
                let got = measure_to(&m.body, 1e-9).unwrap().volume;
                assert!(
                    (got - want).abs() <= 1e-5,
                    "legs {legs} {way}: volume {got} vs {want}"
                );
            }
            let bad = violations(&m.body.edit(), Tolerance::default());
            assert!(bad.is_empty(), "legs {legs} {way}: {bad:?}");
        }
    }
}

/// PF3537: the D on no legs (a semicircle of radius 2 closed by its diameter, through the
/// arc's axis) under a section with an edge or a vertex on that axis: the bar `[0.6, 2]`,
/// the triangle and trapezium 2 each side. The arc's run is a half turn, so the
/// lines the walls meet that edge's vertices on are parallel: the vertex was NaN, the rail to
/// it a `Defect(Curve(NotFinite(Direction)))`. The vertex is now its place, the same point at
/// both ends of the turn. The section reaches the arc's axis, which the mitre lines miss, so
/// the mitre leaves the arc run's cut undefined: both corners are built as their runs' union,
/// each named by a `CornerNotMitred` warning (PF3722), the bar and the triangle the swept set
/// (sweep-review-5's polygon union: 7.227052 to 1.6e-7 and 17.190959 to 4.1e-4). The
/// trapezium, refused `CornerWallLost` before, builds Full clean too, the swept set as well
/// (the same polygon union: 30.039821 to 4e-15). The pin's boxes take the arc's sweep: it fails the bar ("nothing is
/// left") and builds the triangle 8.113014 and the trapezium 14.185654.
#[test]
fn a_section_edge_on_the_axis_of_a_half_turn_next_to_corners_is_not_a_defect() {
    let d = d_with_legs(0.0, &[]);
    for (what, lp, want) in [
        (
            "bar [0.6, 2]",
            polygon(&[[0.6, 0.0], [2.0, 0.0], [2.0, 1.0], [0.6, 1.0]]),
            7.227_052,
        ),
        (
            "triangle 2",
            polygon(&[[-2.0, 0.0], [2.0, 0.0], [0.6, 1.0]]),
            17.190_959,
        ),
        (
            "trapezium 2",
            polygon(&[[-1.0, 0.0], [2.0, 0.0], [1.2, 1.0], [-2.0, 1.0]]),
            30.039_821,
        ),
    ] {
        let m = sweep(
            &region(&[lp]),
            &at_start(&d),
            &path(&d),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        let got = measure_to(&m.body, 1e-9).unwrap().volume;
        assert!((got - want).abs() <= 5e-4, "{what}: volume {got} vs {want}");
        let unmitred = m
            .faces
            .warnings
            .iter()
            .filter(|x| matches!(x.kind, WarningKind::CornerNotMitred { .. }))
            .count();
        assert_eq!(unmitred, 2, "{what}");
        let bad = violations(&m.body.edit(), Tolerance::default());
        assert!(bad.is_empty(), "{what}: {bad:?}");
    }
}

/// The area moment `(area, int x dA)` of the convex polygon `p` (counter-clockwise) cut to
/// `x <= c`.
fn moments_below(p: &[[f64; 2]], c: f64) -> (f64, f64) {
    let mut cut: Vec<[f64; 2]> = Vec::new();
    for (i, &a) in p.iter().enumerate() {
        let b = p[(i + 1) % p.len()];
        if a[0] <= c {
            cut.push(a);
        }
        if (a[0] <= c) != (b[0] <= c) {
            cut.push([c, a[1] + (c - a[0]) / (b[0] - a[0]) * (b[1] - a[1])]);
        }
    }
    let (mut area, mut mx) = (0.0, 0.0);
    for (i, &a) in cut.iter().enumerate() {
        let b = cut[(i + 1) % cut.len()];
        let cross = a[0] * b[1] - b[0] * a[1];
        area += cross / 2.0;
        mx += (a[0] + b[0]) * cross / 6.0;
    }
    (area, mx)
}

/// PF4274: a section not mirrored about a closed path turning one way, reaching past its
/// bend's axis, is swept in smooth runs (the bend's run by sides) as the mitre-trimmed body
/// (PF3469), as the pin builds it, where on the bend's inner side the section reaches the
/// path at every height it has there (`bent::reaches_in`): the 6 x 6 square past the axes
/// of the two radius-2 bends of a 24 x 24 square path with its other two corners sharp
/// (PF4274's own path, `e` 5e-5 and 1e-4 past: the pin's 3651.2791517 and 3651.2662968),
/// and round [`one_round_corner`] bars straddling the path, a trapezoid taller outside, and
/// triangles pointing in, the path run either way. The truth: each point of the section
/// sweeps the length of the mitred offset of the path through it, `int L(x) dA` with
/// `L(x) = 120 - 8x - (2 - pi/2)(2 - x)+` round [`one_round_corner`] (`x` toward its bend),
/// and round the square path `(32 - 2e)^2 - 2(1 - pi/4)(6 - e)^2 - (20 - 2e)^2` over the
/// height 6. Before, all were refused `TightArc`. A section with a slice wholly on the inner
/// side (the bar `[0.75, 2.5]`, a trapezoid taller inside) was refused until PF4361: there
/// the runs kept the union of their leads, 2.625 over the pin's mitre; the bend's run by sides
/// is now cut by the mitre at each of its corners (PF4369), as the pin's box cuts it, and
/// builds the pin's 186.914685 for the bar. The trapezoid builds the pin's figure, over the
/// truth where its slices lie wholly past the bend's axis (a pin bug carried, docs/12).
#[test]
fn an_unmirrored_section_past_a_bend_round_a_path_turning_one_way_is_mitred() {
    let check = |what: &str, made: Result<scx_make::Made<_>, MakeError>, truth: f64| {
        let b = made.unwrap_or_else(|err| panic!("{what}: {err:?}")).body;
        assert_full(&b, what);
        let bad = violations(&b.edit(), Tolerance::default());
        assert!(bad.is_empty(), "{what}: {bad:?}");
        assert!(b.removed().is_empty(), "{what}: {:?}", b.removed());
        let m = measure_to(&b, 1e-13).unwrap();
        assert!(
            (m.volume - truth).abs() <= m.error.volume + 1e-13 * truth,
            "{what}: {} vs {truth}",
            m.volume
        );
    };
    // PF4274: the square path, two corners rounded 2, the square past their axes by `e`
    let turtle = |steps: &[(bool, f64)]| {
        let (mut at, mut phi) = (Point3::ORIGIN, 0.0_f64);
        let mut out = Vec::new();
        for &(bend, v) in steps {
            if bend {
                let centre = at + Vec3::new(fmath::cos(phi), 0.0, -fmath::sin(phi)) * 2.0;
                out.push(Piece::Arc {
                    centre,
                    axis: unit(0.0, 1.0, 0.0),
                    start: at,
                    angle: v,
                });
                phi += v;
                at = centre + Vec3::new(-fmath::cos(phi), 0.0, fmath::sin(phi)) * 2.0;
            } else {
                let to = at + Vec3::new(fmath::sin(phi), 0.0, fmath::cos(phi)) * v;
                out.push(line(at, to));
                at = to;
            }
        }
        (out, at)
    };
    let (mut square, end) = turtle(&[
        (false, 20.0),
        (true, FRAC_PI_2),
        (false, 20.0),
        (true, FRAC_PI_2),
        (false, 22.0),
    ]);
    let corner = p3(0.0, 0.0, end.z);
    square.push(line(end, corner));
    square.push(line(corner, Point3::ORIGIN));
    for e in [5e-5, 1e-4] {
        let a = 2.0 + e;
        let sq = polygon(&[[a - 6.0, -3.0], [a, -3.0], [a, 3.0], [a - 6.0, 3.0]]);
        let r = 6.0 - e;
        let truth = 6.0
            * ((32.0 - 2.0 * e) * (32.0 - 2.0 * e)
                - 2.0 * (1.0 - FRAC_PI_4) * r * r
                - (20.0 - 2.0 * e) * (20.0 - 2.0 * e));
        let made = sweep(
            &region(&[sq]),
            &plain(),
            &path(&square),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        );
        check(&format!("square path, e = {e:e}"), made, truth);
    }
    // round the rectangle with one corner rounded 2, `x` toward the bend either way
    let k = 2.0 - FRAC_PI_2;
    let sections: [(&str, &[[f64; 2]]); 6] = [
        (
            "bar [-1, 2.5]",
            &[[-1.0, 0.0], [2.5, 0.0], [2.5, 1.0], [-1.0, 1.0]],
        ),
        (
            "bar [-3, 2.2]",
            &[[-3.0, 0.0], [2.2, 0.0], [2.2, 1.0], [-3.0, 1.0]],
        ),
        (
            "trapezoid taller outside",
            &[[-3.0, -1.0], [2.5, 0.0], [2.5, 1.0], [-3.0, 2.0]],
        ),
        ("triangle in", &[[-2.0, 0.0], [2.5, 0.5], [-2.0, 1.0]]),
        ("triangle in past", &[[-2.0, 0.0], [4.0, 0.5], [-2.0, 1.0]]),
        // a slice wholly inside (PF4361)
        (
            "bar [0.75, 2.5]",
            &[[0.75, 0.0], [2.5, 0.0], [2.5, 1.0], [0.75, 1.0]],
        ),
    ];
    let pieces = one_round_corner();
    let back = reversed(&pieces);
    for (what, p) in sections {
        let (a, mx) = moments_below(p, f64::INFINITY);
        let (a2, mx2) = moments_below(p, 2.0);
        let truth = 120.0 * a - 8.0 * mx - k * (2.0 * a2 - mx2);
        let made = sweep(
            &region(&[polygon(p)]),
            &at_start(&pieces),
            &path(&pieces),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        );
        check(what, made, truth);
        // run the other way the bend lies toward `-x`: the section mirrored to match
        let mut flipped: Vec<[f64; 2]> = p.iter().map(|q| [-q[0], q[1]]).collect();
        flipped.reverse();
        let made = sweep(
            &region(&[polygon(&flipped)]),
            &at_start(&back),
            &path(&back),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        );
        check(&format!("{what}, reversed"), made, truth);
    }
    // the trapezoid taller inside: its slices near its bottom and top lie wholly past the
    // bend's axis, where the bend's run sweeps points the mitre-trimmed body leaves out; the
    // pin keeps them (docs/12 `sweep-slice-past-bend-axis-kept`), and so does the port, at
    // the pin's 1293.0676017540552, 0.0175 over the truth
    let trapezoid = [[-3.0, 0.0], [2.5, -1.0], [2.5, 2.0], [-3.0, 1.0]];
    let (a, mx) = moments_below(&trapezoid, f64::INFINITY);
    let (a2, mx2) = moments_below(&trapezoid, 2.0);
    let truth = 120.0 * a - 8.0 * mx - k * (2.0 * a2 - mx2);
    let pin = 1_293.067_601_754_055;
    assert!(pin - truth > 0.017, "{pin} vs {truth}");
    let made = sweep(
        &region(&[polygon(&trapezoid)]),
        &at_start(&pieces),
        &path(&pieces),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    );
    check("trapezoid taller inside", made, pin);
}

/// sweep-review-4 FIX 1 and 2: the routes that sweep a closed path past a bend's centre in
/// smooth runs (PF3072) or cut a line whose mitres meet (PF3073) take only a section mirrored
/// about the path with no hole (the notch and cavity semantics are PF3469's). Each of these
/// came out off the swept set on those routes and is refused as before: the L (concave corner
/// rounded 1, a convex one 2) under a bar lying to one side of the path; the D on legs 1 and
/// the triangle with one tip rounded 2 under a bar 3 each side holed off its middle, both run
/// the other way (the D's came out with Full findings in 4 shells). Where every run of such a
/// section is cut by the mitre at its cut corners the route is taken (PF4361): the 40 x 20
/// rectangle with one corner rounded 2 under the bar `[0.75, 2.5]`, once here, is now
/// [`an_unmirrored_section_past_a_bend_round_a_path_turning_one_way_is_mitred`]'s; these
/// keep a corner unmitred, refused as before, the L and the D now by the name of a corner whose
/// walls meet on a curve (PF10913), which is asked first.
#[test]
fn an_asymmetric_or_holed_section_past_a_bend_round_a_closed_path_is_refused() {
    let bar = |a0: f64, a1: f64| polygon(&[[a0, 0.0], [a1, 0.0], [a1, 1.0], [a0, 1.0]]);
    let holed = vec![
        bar(-3.0, 3.0),
        polygon(&[[-1.5, 0.3], [-1.5, 0.7], [0.6, 0.7], [0.6, 0.3]]),
    ];
    let l = filleted(
        &[
            [0.0, 0.0],
            [0.0, 12.0],
            [5.0, 12.0],
            [5.0, 5.0],
            [12.0, 5.0],
            [12.0, 0.0],
        ],
        &[0.0, 2.0, 0.0, 1.0, 0.0, 0.0],
    );
    let tri = filleted(&[[0.0, 0.0], [5.0, 8.66], [10.0, 0.0]], &[0.0, 2.0, 0.0]);
    for (what, loops, pieces, curved) in [
        ("L, bar [1.35, 4.5]", vec![bar(1.35, 4.5)], l, Some(0)),
        (
            "D legs 1 reversed, holed",
            holed.clone(),
            reversed(&d_with_legs(1.0, &[])),
            Some(1),
        ),
        ("rounded tip reversed, holed", holed, reversed(&tri), None),
    ] {
        let e = refusal(&loops, &at_start(&pieces), &pieces);
        let as_named = match e {
            MakeError::Unsupported(Unsupported::CornerCurved { corner }) => curved == Some(corner),
            MakeError::Refused(Refusal::TightArc { .. } | Refusal::MitresMeet { .. })
            | MakeError::Unsupported(Unsupported::CornerWallLost { .. }) => curved.is_none(),
            _ => false,
        };
        assert!(as_named, "{what}: {e:?}");
    }
}

/// PF3346: a unit circle swept round a bend of radius 2 over `angle`, past the bend's axis by
/// `e` (`e < 0` short of it) within the corner band `near` (`zone_for_size(2) sqrt 2`), is
/// split at its touch and turns in place there. The exact sweep's volume short of the axis
/// (Pappus) over the bend angle.
fn touching_circle_truth(e: f64, angle: f64) -> f64 {
    angle * PI * (1.0 - e)
}

fn touching_circle(e: f64, angle: f64) -> Result<Brep, MakeError> {
    let arc = Piece::Arc {
        centre: p3(2.0, 0.0, 0.0),
        axis: unit(0.0, 1.0, 0.0),
        start: p3(0.0, 0.0, 0.0),
        angle,
    };
    sweep(
        &region(&[vec![circle([1.0 + e, 0.0], 1.0, true)]]),
        &plain(),
        &path(&[arc]),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .map(|m| m.body)
}

/// PF3346: short of the axis the turning vertex's walls are the exact ring tori, each closing
/// to it by a collapsed side (main snapped those within the zone to the horn torus between,
/// moving the tube by `e / 2`: volume off `1.5 e` of it, and a Defect at `5e-6`), so the sweep
/// is Full clean with Pappus' volume at every `e`, for a quarter bend and for bends past a
/// half turn (each collapsed side then runs more than half way round its ring's `u`).
#[test]
fn a_circle_touching_a_lone_bends_axis_keeps_its_walls_exact() {
    for angle in [FRAC_PI_2, 1.5 * PI, TAU - 0.01] {
        for e in [-2e-5, -1.4e-5, -1.2e-5, -1e-5, -5e-6, -1e-6, -1e-10, -1e-14] {
            // past the band (main's PF3274: a lone bend's band is the zone), the vertices of
            // caps 0.01 apart are within the coincidence there, or the near rim has no exact
            // pcurve (as on main alone, PF3540): not this case
            if e <= -doc().resolution().zone().mm() && angle > 1.5 * PI {
                continue;
            }
            let b = touching_circle(e, angle).unwrap();
            let what = format!("bend {angle}, short by {e:e}");
            assert_full(&b, &what);
            let m = measure_to(&b, 1e-13).unwrap();
            let want = touching_circle_truth(e, angle);
            assert!(
                (m.volume - want).abs() <= 1e-12 * want,
                "{what}: {} vs {want}",
                m.volume
            );
        }
    }
}

/// The integral of the distance from a lone bend's axis over the lens of [`touching_circle`]'s
/// unit circle past it by `e` (its centre `c = 1 - e` from the axis), in closed form: with
/// `y` across the circle from its centre, the lens is `y` in `[-1, -c]`, its moment
/// `int -(y + c) 2 sqrt(1 - y^2) dy = 2/3 s^3 + c^2 s - c acos(c)`, `s = sqrt(1 - c^2)`.
/// The terms cancel to `e^(5/2)`, each rounded to its own size (`s`, about `sqrt(2 e)`),
/// so the moment is good to about `1e-16 sqrt(e)`: far under any volume's rounding here.
/// (PF3544: the midpoint rule it replaces was `1.2e-9` short at `e = 0.1`.)
fn lens_moment(e: f64) -> f64 {
    let c = 1.0 - e;
    let s = (1.0 - c * c).sqrt();
    2.0 / 3.0 * s * s * s + c * c * s - c * fmath::acos(c)
}

/// The true volume [`touching_circle`] sweeps (PF3544): Pappus' signed volume counts the lens
/// against the rest; the lens back (`angle L`), and the lens again over the turn it sweeps
/// outside the rest's. The side past the axis turns the other way round it; up to a half
/// turn all of its sweep is outside the near side's, past a half turn the near side's sweep
/// covers it over `angle - pi` of its turn, leaving `2 pi - angle`.
fn touching_circle_true(e: f64, angle: f64) -> f64 {
    touching_circle_truth(e, angle) + (angle + angle.min(TAU - angle)) * lens_moment(e)
}

/// The volume of `b` within the record's bound and the measure's error of `truth`; the
/// measure asked to `1e-13` relative, looser where it cannot reach that (a far frame).
fn assert_true_volume(b: &Brep, truth: f64, what: &str) {
    let mass = [1e-13, 1e-12, 1e-11, 1e-10]
        .into_iter()
        .find_map(|a| measure_to(b, a).ok())
        .unwrap_or_else(|| panic!("{what}: no measure"));
    let bound: f64 = b.removed().iter().map(|r| r.bound).sum();
    let off = (mass.volume - truth).abs();
    assert!(
        off <= bound + mass.error.volume + 1e-12 * truth,
        "{what}: volume {} vs truth {truth} (off {off:e}, bound {bound:e}, error {:e})",
        mass.volume,
        mass.error.volume
    );
}

/// PF3346 re-expected after main's PF3274 (lone-bend band = the zone): a circle past a lone
/// bend's axis by more than the zone sweeps by sides past the axis (`bent`), its lens turning
/// the other way round the axis. At a bend of 0.3, a quarter and three quarters it is Full
/// clean with the true volume ([`touching_circle_true`]); a lens whose sector's largest ball
/// is under the zone is gone (`Removal::Opened`, warned, PF3489), the volume within the
/// record's bound. Main refused the quarter and three quarters past by `1.4e-5`, and three
/// quarters past by `1.2e-5`, `CornerJoin` (an `SsiPair` unresolved on the axis, PF3544):
/// the near side's wall and the lens's meet only at their poles, which `at_poles` proves.
#[test]
fn a_circle_past_a_lone_bends_axis_by_the_zone_sweeps_its_lens_once() {
    for e in [1.2e-5, 1.4e-5] {
        for angle in [0.3, FRAC_PI_2, 1.5 * PI] {
            let what = format!("bend {angle}, past by {e:e}");
            let m = touching_made_in(&plain(), [2.0, 1.0], e, angle)
                .unwrap_or_else(|x| panic!("{what}: {x:?}"));
            assert_full(&m.body, &what);
            let bad = violations(&m.body.edit(), Tolerance::default());
            assert!(bad.is_empty(), "{what}: {bad:?}");
            assert_warned_per_record(&m.body, &m.faces.warnings, &what);
            assert_true_volume(&m.body, touching_circle_true(e, angle), &what);
        }
    }
}

/// [`touching_circle`] in `frame` past by `e` at bends from 0.05 to a whole turn less 0.05
/// (13 steps), a quarter, a half and three quarters: Full clean, every record warned, the
/// true volume within the bound ([`assert_true_volume`]).
fn assert_every_bend_sweeps_its_lens_once(frame: &Frame, e: f64, what: &str) {
    let mut angles: Vec<f64> = (0..=12)
        .map(|k| 0.05 + (TAU - 0.1) * f64::from(k) / 12.0)
        .collect();
    angles.extend([FRAC_PI_2, PI, 1.5 * PI]);
    for angle in angles {
        let what = format!("{what}, bend {angle}, past by {e:e}");
        let m = touching_made_in(frame, [2.0, 1.0], e, angle)
            .unwrap_or_else(|x| panic!("{what}: {x:?}"));
        assert_full(&m.body, &what);
        let bad = violations(&m.body.edit(), Tolerance::default());
        assert!(bad.is_empty(), "{what}: {bad:?}");
        assert_warned_per_record(&m.body, &m.faces.warnings, &what);
        assert_true_volume(&m.body, touching_circle_true(e, angle), &what);
    }
}

/// PF3544: a circle past a lone bend's axis, from just over the zone to a tenth of its
/// radius, at every bend angle up to a whole turn: Full clean, the self-overlap near the axis
/// counted once. Past a half turn the near side's sweep covers the lens's over `angle - pi`
/// of its turn, and the lens's side is the wedge it adds (`bent`'s `covered`). Main refused
/// from a quarter turn on (`SsiPair` unresolved at the axis, or the boolean's edge on the
/// axis, `Nurbs` at `Imprint`), and near a whole turn (`Refusal::Turn`).
#[test]
fn a_circle_past_a_lone_bends_axis_sweeps_its_lens_once_at_every_bend() {
    for e in [1.4e-5, 2e-4, 1e-3, 0.1] {
        assert_every_bend_sweeps_its_lens_once(&plain(), e, "plain");
    }
}

/// PF3544 review (F1): past a half turn the side past a lone bend's axis turns whole
/// (main's route, the pin's) wherever it stands more than the zone off both of the near
/// side's caps, so a circle past the axis by a tenth is certified Full clean, no sampled
/// warning, as main built it, in every frame. It is turned as the wedge it adds only where
/// it stands within the zone of a cap (`bent`'s `thin_at_a_cap`): a thousandth past, just
/// past a half turn (the sliver by the near side's start cap, which the union left
/// undecided), Full clean; and just short of a whole turn (its revolve whole refused,
/// `Refusal::Turn`), where the wedge is thinner than the resolution and gone (`Opened`,
/// warned). The true volume within the record's bound each time.
#[test]
fn a_far_side_past_a_half_turn_turns_whole_unless_it_stands_within_the_zone_of_a_cap() {
    let sampled = |w: &[scx_brep::op::Warning]| {
        w.iter()
            .any(|w| matches!(w.kind, WarningKind::Sampled { .. }))
    };
    for (k, frame) in four_frames().iter().enumerate() {
        for angle in [3.5, 4.0, 1.5 * PI, 5.5, 6.2] {
            let what = format!("frame {k}, bend {angle}, past by 0.1");
            let m = touching_made_in(frame, [2.0, 1.0], 0.1, angle)
                .unwrap_or_else(|x| panic!("{what}: {x:?}"));
            assert_full(&m.body, &what);
            assert!(
                !sampled(&m.faces.warnings),
                "{what}: {:?}",
                m.faces.warnings
            );
            assert!(
                m.body.removed().is_empty(),
                "{what}: {:?}",
                m.body.removed()
            );
            assert_true_volume(&m.body, touching_circle_true(0.1, angle), &what);
        }
    }
    for (angle, gone) in [(PI + 0.01, false), (TAU - 0.01, true)] {
        let what = format!("bend {angle}, past by 1e-3");
        let m = touching_made_in(&plain(), [2.0, 1.0], 1e-3, angle)
            .unwrap_or_else(|x| panic!("{what}: {x:?}"));
        assert_full(&m.body, &what);
        assert_warned_per_record(&m.body, &m.faces.warnings, &what);
        let hows: Vec<_> = m.body.removed().iter().map(|r| r.how).collect();
        assert_eq!(
            hows,
            if gone {
                vec![scx_brep::op::Removal::Opened]
            } else {
                Vec::new()
            },
            "{what}"
        );
        assert_true_volume(&m.body, touching_circle_true(1e-3, angle), &what);
    }
}

/// PF3544 fix round 2: a circle of radius 5 past the axis of a bend of radius 100 by
/// 1.2e-5, just over the zone, just past a half turn (`pi + 0.01`, 3.5): its side past the
/// axis stands within the zone of the near side's start cap (`bent`'s `thin_at_a_cap`), so
/// it turns as the wedge it adds (two `NurbsEdgeFoot` feet, warned). Main refused these
/// (`SsiPair` unresolved at the axis); the pin builds them, 5 faces, its volume within
/// 1.3e-11 of the truth. Full clean, testkit clean, the true volume in every frame. In the
/// plain frame the measure gives up (`StepControl`) on the wedge's face at `1e-10` relative
/// and below, and meets `1e-9` within 1e-11 of the truth: the measure's limit, not the
/// body's, so the ladder here goes on to `1e-9`.
#[test]
fn a_large_bends_far_side_just_past_a_half_turn_by_just_over_the_zone_is_true() {
    let (e, r) = (1.2e-5, 5.0);
    let l = r * r * r * lens_moment(e / r);
    for (k, frame) in four_frames().iter().enumerate() {
        for angle in [PI + 0.01, 3.5] {
            let what = format!("frame {k}, bend {angle}, 100:5 past by {e:e}");
            let m = touching_made_in(frame, [100.0, r], e, angle)
                .unwrap_or_else(|x| panic!("{what}: {x:?}"));
            assert_full(&m.body, &what);
            let bad = violations(&m.body.edit(), Tolerance::default());
            assert!(bad.is_empty(), "{what}: {bad:?}");
            assert_warned_per_record(&m.body, &m.faces.warnings, &what);
            assert!(
                m.body.removed().is_empty(),
                "{what}: {:?}",
                m.body.removed()
            );
            // Pappus, the lens back over `angle` and again over the `2 pi - angle` it
            // sweeps outside the near side's (`touching_circle_true`)
            let truth = angle * PI * r * r * (r - e) + TAU * l;
            let mass = [1e-13, 1e-12, 1e-11, 1e-10, 1e-9]
                .into_iter()
                .find_map(|a| measure_to(&m.body, a).ok())
                .unwrap_or_else(|| panic!("{what}: no measure"));
            let off = (mass.volume - truth).abs();
            assert!(
                off <= mass.error.volume + 1e-12 * truth,
                "{what}: {} (error {:e}) vs {truth}",
                mass.volume,
                mass.error.volume
            );
        }
    }
}

/// PF3544: as [`a_circle_past_a_lone_bends_axis_sweeps_its_lens_once_at_every_bend`], in a
/// turned frame, far from the origin, and both (`four_frames`), from a thousandth past.
#[test]
fn a_circle_past_a_lone_bends_axis_sweeps_its_lens_once_in_any_frame() {
    let frames = four_frames();
    for (k, frame) in frames.iter().enumerate().skip(1) {
        for e in [1e-3, 0.1] {
            assert_every_bend_sweeps_its_lens_once(frame, e, &format!("frame {k}"));
        }
    }
}

/// PF4230 (plain frame): a circle past a lone bend's axis by `5e-5` to `3e-4`, a quarter and
/// three quarters round. The sides' union left pairs of pieces of the two procedural walls
/// undecided on the axis (`CornerJoin(SsiPair { Procedural, Procedural, Unresolved })`). The
/// pin searches such pairs from their middles (`find_interior_curves_from_node_pairs`) and
/// finds no curve there; so does the general intersector's sampled arm now
/// (`Owed::InteriorStart`): the body builds at the swept volume (the lens counted as in
/// [`a_circle_past_a_lone_bends_axis_by_the_zone_sweeps_its_lens_once`]), with no finding. The
/// Full check's own crossing test is certified and leaves the walls' pair undecided on the
/// axis from `1e-4` on. The turned and far frames still refuse (`Nurbs { EdgeSurface }`).
#[test]
fn a_circle_past_a_lone_bends_axis_sweeps_a_quarter_and_three_quarters_round() {
    for e in [5e-5, 1e-4, 3e-4] {
        for angle in [FRAC_PI_2, 1.5 * PI] {
            let what = format!("bend {angle}, past by {e:e}");
            let b = touching_circle(e, angle).unwrap_or_else(|x| panic!("{what}: {x:?}"));
            let found =
                scx_check::check(&b, &mut PlainCx::new().cx(&doc()), scx_check::Scope::Full)
                    .unwrap();
            assert!(found.list.is_empty(), "{what}: {:?}", found.list);
            assert!(found.undecided.len() <= 1, "{what}: {:?}", found.undecided);
            let v = measure_to(&b, 1e-13).unwrap().volume;
            let want = touching_circle_truth(e, angle) + 2.0 * angle * lens_moment(e);
            assert!((v - want).abs() <= 1e-9 * want, "{what}: {v} vs {want}");
        }
    }
}

/// PF3346: [`touching_circle`] in the world `frame` (the bend's plane its xz, the axis along
/// its y through `(2, 0, 0)`).
fn touching_circle_in(frame: &Frame, e: f64, angle: f64) -> Result<Brep, MakeError> {
    touching_sized_in(frame, [2.0, 1.0], e, angle)
}

/// PF3346: a bend of radius `big` about the world `frame`'s y through `(big, 0, 0)`, a circle
/// of radius `r` reaching `e` past its axis.
fn touching_sized_in(
    frame: &Frame,
    [big, r]: [f64; 2],
    e: f64,
    angle: f64,
) -> Result<Brep, MakeError> {
    touching_made_in(frame, [big, r], e, angle).map(|m| m.body)
}

/// [`touching_sized_in`] with its faces and warnings.
fn touching_made_in(
    frame: &Frame,
    [big, r]: [f64; 2],
    e: f64,
    angle: f64,
) -> Result<scx_make::Made<SweepFaces>, MakeError> {
    touching_then_made_in(frame, [big, r], e, angle, None)
}

/// [`touching_made_in`], the bend followed by a line along the world `frame`'s `after` from
/// its end where given (a half turn ends at `(2 big, 0, 0)` heading `-z`, so any `after` off
/// `-z` makes a sharp corner there: `cornered::swept`).
fn touching_then_made_in(
    frame: &Frame,
    [big, r]: [f64; 2],
    e: f64,
    angle: f64,
    after: Option<Vec3>,
) -> Result<scx_make::Made<SweepFaces>, MakeError> {
    let w = |p: Point3| frame.to_world(p);
    let v = |d: Vec3| {
        (w(Point3::ORIGIN + d) - w(Point3::ORIGIN))
            .normalized()
            .unwrap()
    };
    let arc = Piece::Arc {
        centre: w(p3(big, 0.0, 0.0)),
        axis: v(Vec3::new(0.0, 1.0, 0.0)),
        start: w(Point3::ORIGIN),
        angle,
    };
    let at = Frame::new(
        w(Point3::ORIGIN),
        v(Vec3::new(0.0, 0.0, 1.0)).as_vec(),
        v(Vec3::new(1.0, 0.0, 0.0)).as_vec(),
    )
    .unwrap();
    let mut pieces = vec![arc];
    if let Some(d) = after {
        let end = w(p3(2.0 * big, 0.0, 0.0));
        pieces.push(line(end, end + (w(Point3::ORIGIN + d) - w(Point3::ORIGIN))));
    }
    sweep(
        &region(&[vec![circle([big - r + e, 0.0], r, true)]]),
        &at,
        &path(&pieces),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
}

/// The block `[x0, x0 + dx] x [y0, y0 + dy] x [z0, z0 + dz]`.
fn box_at(min: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(
        p3(min[0], min[1], min[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_testkit::bodies::made::block(&frame, size.map(Length::from_mm), &doc())
        .unwrap()
        .body
}

/// PF3346 (bend-review-4 item 1): past a half turn a Boolean that cuts the tube's wall
/// rewrites the ring-torus face's loops, and the pcurve writer derives the collapsed side
/// at the turning vertex from the surface (the inner circle's `u` line, as at a horn
/// torus's pole), so the result is Full clean: the slab `|y| < 0.3` through the turning
/// vertex (Pappus on the strip: `theta (1 - e)` times its area), a small block off the
/// outer wall (less than the block's own volume removed), and the half space `y > 0`
/// (half the tube). The writer read the collapsed side as a point there, which put the
/// loop a whole turn round (`Defect(Loops)`).
#[test]
fn booleans_on_a_circle_touching_a_lone_bends_axis_past_a_half_turn_are_clean() {
    let (h, r) = (0.3, 1.0_f64);
    let strip = 2.0 * (h * (r * r - h * h).sqrt() + r * r * fmath::asin(h / r));
    let slab = box_at([-10.0, -h, -10.0], [20.0, 2.0 * h, 20.0]);
    let block = box_at([-0.2, -0.2, 0.05], [0.4, 0.4, 0.2]);
    let half = box_at([-10.0, 0.0, -10.0], [20.0, 5.0, 20.0]);
    for angle in [3.5, 1.5 * PI] {
        for e in [-1e-6, -1e-10] {
            let b = touching_circle(e, angle).unwrap();
            let tube = touching_circle_truth(e, angle);
            for (name, tool, op) in [
                ("slab", &slab, BooleanOp::Intersect),
                ("block", &block, BooleanOp::Subtract),
                ("half", &half, BooleanOp::Subtract),
            ] {
                let what = format!("bend {angle}, short by {e:e}, {name}");
                let got = boolean(&b, tool, op, &mut PlainCx::new().cx(&doc()))
                    .unwrap_or_else(|x| panic!("{what}: {x:?}"))
                    .body;
                assert_full(&got, &what);
                let v = measure_to(&got, 1e-13).unwrap().volume;
                match name {
                    "slab" => {
                        let want = angle * (1.0 - e) * strip;
                        assert!((v - want).abs() <= 1e-11 * want, "{what}: {v} vs {want}");
                    }
                    "half" => {
                        let want = 0.5 * tube;
                        assert!((v - want).abs() <= 1e-11 * want, "{what}: {v} vs {want}");
                    }
                    _ => assert!(v < tube && v > tube - 0.032, "{what}: {v} of {tube}"),
                }
            }
        }
    }
}

/// PF3346 (bend-review-4 items 2 and 3): the turning vertex's accuracy covers the inner
/// circle its walls' collapsed sides image, `rho + |e|` from it (`rho = |e| / |cos(theta /
/// 2)|`, its distance from the axis), past a half turn too, so a bend of 5 short by 1.4e-5
/// is Full clean; and where that reach passes the capture distance (a half turn exactly,
/// whose tangent lines are parallel, here in a frame far from the origin where rounding
/// lets them meet anywhere) the arc is refused by name.
#[test]
fn a_turning_vertex_records_its_reach_over_the_inner_circle() {
    for e in [-1.41e-5, -1.4e-5, -1e-5] {
        let b = touching_circle(e, 5.0).unwrap();
        let what = format!("bend 5, short by {e:e}");
        assert_full(&b, &what);
        let v = measure_to(&b, 1e-13).unwrap().volume;
        let want = touching_circle_truth(e, 5.0);
        assert!((v - want).abs() <= 1e-12 * want, "{what}: {v} vs {want}");
    }
    let far = Frame::new(
        p3(137.0, 251.0, -93.0),
        Vec3::new(-0.3, 0.7, 0.2),
        Vec3::new(1.0, 1.0, 0.0),
    )
    .unwrap();
    // bend-review-5 FIX 1: a half turn with the circle on the axis to its rounding (a horn
    // torus) builds exact, as main did in the far frame; in frames 0 and 1 it is no worse
    // than main's Defect(Winds) there. Crossing the axis by 1e-10 has its lens cut off and
    // the rest swept exact (PF3400: the spindle torus's outer arc, no longer the horn torus
    // snapped by `e / 2`). Full decides frames 0 and 1 clean (PF3541: in the moved frame the
    // horn wall's two rims leave the axis tangent, read along the wall's normal); in the far
    // frame the spindle wall's two meridians leave the pole in one plane through the normal,
    // a `LoopsCross` left undecided (PF3541, still open there).
    let moved = Frame::new(
        p3(3.0, -1.0, 2.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    for (k, frame) in [plain(), moved, far].iter().enumerate() {
        for e in [-1e-14, 0.0, 1e-14, 1e-10] {
            let what = format!("frame {k}, half turn R100 r5 past by {e:e}");
            match touching_sized_in(frame, [100.0, 5.0], e, PI) {
                Ok(b) => {
                    if k == 2 && e > 1e-12 {
                        assert_full_but_pf3541(&b, &what);
                    } else {
                        assert_full(&b, &what);
                    }
                    let v = measure_to(&b, 1e-13).unwrap().volume;
                    let want = PI * PI * 25.0 * (5.0 - e);
                    // the horn torus's snap moves the tube by `e / 2` (to 1e-14 past); past by
                    // 1e-10 the lens's moment is under 1e-24
                    let rel = 1e-12 + e.abs() / 5.0;
                    assert!((v - want).abs() <= rel * want, "{what}: {v} vs {want}");
                }
                Err(MakeError::Defect(_)) if k < 2 => {}
                Err(x) => panic!("{what}: {x:?}"),
            }
        }
    }
    // short of the axis by the zone or more, a lone bend's circle keeps off the axis (main's
    // PF3274 band is the zone): the exact ring torus, Full clean with Pappus' volume (the 12-12
    // TightArc acceptance at 1.4e-5 is superseded)
    for frame in [plain(), far] {
        for e in [-1.2e-5, -1.4e-5] {
            let what = format!("half turn short by {e:e}");
            let b = touching_circle_in(&frame, e, PI).unwrap_or_else(|x| panic!("{what}: {x:?}"));
            assert_full(&b, &what);
            let v = measure_to(&b, 1e-13).unwrap().volume;
            let want = touching_circle_truth(e, PI);
            assert!((v - want).abs() <= 1e-12 * want, "{what}: {v} vs {want}");
        }
    }
}

/// PF3470 (bend-review-5 note 3): a lone bend just past a half turn (3.2, and pi + 1e-3) with
/// the circle short of its axis by less than the zone (1e-6, 5e-6) was refused `TightArc` by
/// `turns`' run-spread test (`spread > 2 size + zone`), whose derived reach (`rho + e`) is far
/// under the capture distance. Since PF3274 a lone bend's vertex is its places' foot on the
/// axis, `e` from each, so that test no longer fires on a lone bend: each builds Full clean
/// with Pappus' volume, within the horn sliver's `e / 2` where the walls snap (PF3346), in the
/// plain frame and a moved one. (The pin builds these too, with Pappus' volume.)
#[test]
fn a_lone_bend_just_past_a_half_turn_short_of_its_axis_builds() {
    let moved = Frame::new(
        p3(3.0, -1.0, 2.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    for (k, frame) in [plain(), moved].iter().enumerate() {
        for angle in [3.2, PI + 1e-3] {
            for e in [-1e-6, -5e-6] {
                let what = format!("frame {k}, bend {angle}, short by {e:e}");
                let b =
                    touching_circle_in(frame, e, angle).unwrap_or_else(|x| panic!("{what}: {x:?}"));
                assert_full(&b, &what);
                let v = measure_to(&b, 1e-13).unwrap().volume;
                let want = touching_circle_truth(e, angle);
                let rel = 1e-12 + e.abs();
                assert!((v - want).abs() <= rel * want, "{what}: {v} vs {want}");
            }
        }
    }
}

/// PF3346 (12-12 ruling on bend-touch-6's question): a half turn short of the axis by less
/// than the zone would need the ring tori's vertex past the capture distance, but the gap is
/// under the resolution, so it is removed, never refused: the walls at the turning vertex
/// snap to the horn torus (main's route), each named `FeatureRemoved` (collapsed), and the
/// body records the sliver with a bound that covers the volume it moved from Pappus'. The
/// profile's rim edges there record an accuracy covering the gap `d` between the profile
/// circle and the horn tube at the same angle (PF3526: main's exact pcurve check gave
/// `Defect(NeedsFit)` at 5e-6), so every case builds with Pappus' volume within the record:
/// far frame R100 r5 at 1e-10 to 5e-6, R2 r1 in frame 0 at 5e-6 and 9.99e-6, and R2 r1 in
/// the far frame at 5e-6, each Full clean (the last left a cap `LoopsCross` undecided for
/// precision before PF3541). At the zone or more short of the axis, the exact ring torus.
#[test]
fn a_half_turn_short_of_the_axis_under_the_zone_snaps_to_the_horn_torus() {
    let far = Frame::new(
        p3(137.0, 251.0, -93.0),
        Vec3::new(-0.3, 0.7, 0.2),
        Vec3::new(1.0, 1.0, 0.0),
    )
    .unwrap();
    let cases = [
        (far, [100.0, 5.0], -1e-10),
        (far, [100.0, 5.0], -1e-9),
        (far, [100.0, 5.0], -1e-6),
        (far, [100.0, 5.0], -5e-6),
        (far, [2.0, 1.0], -5e-6),
        (plain(), [2.0, 1.0], -5e-6),
        (plain(), [2.0, 1.0], -9.99e-6),
    ];
    for (frame, [big, r], e) in cases {
        let what = format!("half turn R{big} r{r} short by {e:e}");
        let made =
            touching_made_in(&frame, [big, r], e, PI).unwrap_or_else(|x| panic!("{what}: {x:?}"));
        let b = &made.body;
        assert_full(b, &what);
        let removed = b.removed();
        assert!(!removed.is_empty(), "{what}: no record");
        assert!(
            made.faces.warnings.iter().all(|w| matches!(
                w.kind,
                WarningKind::FeatureRemoved {
                    how: scx_brep::op::Removal::Collapsed
                }
            )) && made.faces.warnings.len() == removed.len(),
            "{what}: {:?}",
            made.faces.warnings
        );
        let bound: f64 = removed.iter().map(|r| r.bound).sum();
        let v = measure_to(b, 1e-13).unwrap().volume;
        let want = PI * PI * r * r * (r - e);
        assert!(
            (v - want).abs() <= bound + 1e-12 * want,
            "{what}: {v} vs {want}, bound {bound}"
        );
        // the bound is the sliver's, not the tube's
        assert!(bound <= 100.0 * e.abs() * want / r, "{what}: bound {bound}");
    }
    // at the zone or more short of the axis, the exact ring torus (main's PF3274 band)
    let what = "R100 r5 short by 1.4e-5";
    let b = touching_sized_in(&far, [100.0, 5.0], -1.4e-5, PI)
        .unwrap_or_else(|x| panic!("{what}: {x:?}"));
    assert_full(&b, what);
    assert!(b.removed().is_empty(), "{what}: {:?}", b.removed());
    let v = measure_to(&b, 1e-13).unwrap().volume;
    let want = PI * PI * 25.0 * (5.0 + 1.4e-5);
    assert!((v - want).abs() <= 1e-12 * want, "{what}: {v} vs {want}");
}

/// What a sweep says it removed: each warning but the body's Sampled records' (a retry the
/// sweep took, row PF3740) a `FeatureRemoved` of a record's kind on a live entity of the body,
/// one per record, and at least one; every record `Collapsed` (a side past a lone bend's axis
/// the cut left empty, `bent::dropped`, mostly; the horn's slivers) or `Opened` (a fin past
/// it, PF3400).
fn assert_removed_as_warned(made: &scx_make::Made<SweepFaces>, what: &str) {
    let b = &made.body;
    assert!(!b.removed().is_empty(), "{what}: no record");
    let sampled = scx_brep::op::sampled_warnings(b);
    let owed: Vec<&scx_brep::op::Warning> = made
        .faces
        .warnings
        .iter()
        .filter(|w| matches!(w.kind, WarningKind::Sampled { .. }))
        .collect();
    assert_eq!(owed, sampled.iter().collect::<Vec<_>>(), "{what}");
    assert!(
        b.removed().iter().all(|r| matches!(
            r.how,
            scx_brep::op::Removal::Collapsed | scx_brep::op::Removal::Opened
        )),
        "{what}: {:?}",
        b.removed()
    );
    assert_warned_per_record(b, &made.faces.warnings, what);
}

/// PF3374: every feature the sweep left out is said in its result, through every join its
/// route takes (the ends' union, the corner cuts and unions, a bend's sides): one
/// `FeatureRemoved` of the record's kind per record on the body, each on a live entity of
/// the body (a face, a vertex, or the solid region where the joins left no entity of its
/// own). The warnings and the records count and kind alike.
fn assert_warned_per_record(b: &Brep, warnings: &[scx_brep::op::Warning], what: &str) {
    let mut said: Vec<scx_brep::op::Removal> = warnings
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::FeatureRemoved { how } => Some(how),
            _ => None,
        })
        .collect();
    let mut kept: Vec<scx_brep::op::Removal> = b.removed().iter().map(|r| r.how).collect();
    said.sort_unstable();
    kept.sort_unstable();
    assert_eq!(
        said,
        kept,
        "{what}: warnings {warnings:?} vs records {:?}",
        b.removed()
    );
    for w in warnings
        .iter()
        .filter(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }))
    {
        let live = match w.entity {
            scx_brep::Entity::Face(f) => b.face(f).is_some(),
            scx_brep::Entity::Vertex(v) => b.vertex(v).is_some(),
            scx_brep::Entity::Region(r) => b.lumps().any(|l| l == r),
            _ => false,
        };
        assert!(live, "{what}: {w:?} names no entity of the body");
    }
}

/// PF3569 (the 12-12 sub-resolution rule), PF3400: a circle crossing a lone bend's axis by
/// less than the zone has its lens past the axis removed, recorded and warned: on the
/// path's side the circle is cut along the axis and swept exact (its arc's wall the
/// spindle torus's outer part), the lens past it a fin thinner than the resolution, gone
/// (`Opened`). Main swept the horn torus, `e / 2` off the circle all round (the whole tube's
/// volume moved by `angle pi r^2 e / 2`, recorded as collapsed slivers), and before that
/// gave `Defect(Pcurve(NeedsFit))` from 5e-6. The swept volume is the truth less the
/// lens's: Pappus over the circle with the lens counted once, `angle (pi r^2 (r - e) + 2 M)`
/// to a half turn and `angle pi r^2 (r - e) + (angle + pi) M` past it (`M` the lens's moment
/// about the axis), within the records' bound. Plain and far frames; a half turn in the far
/// frame leaves its spindle wall's `LoopsCross` undecided, no finding (PF3541).
#[test]
fn a_circle_past_a_lone_bend_s_axis_under_the_zone_is_removed_with_a_warning() {
    let far = Frame::new(
        p3(137.0, 251.0, -93.0),
        Vec3::new(-0.3, 0.7, 0.2),
        Vec3::new(1.0, 1.0, 0.0),
    )
    .unwrap();
    for (k, frame) in [plain(), far].iter().enumerate() {
        for [big, r] in [[2.0, 1.0], [100.0, 5.0], [3.0, 0.1]] {
            for angle in [PI, FRAC_PI_2, 0.3] {
                for e in [1e-9, 1e-7, 5e-6] {
                    assert_past_the_axis(frame, k, [big, r], e, angle);
                }
            }
        }
    }
}

/// One case of [`a_circle_past_a_lone_bend_s_axis_under_the_zone_is_removed_with_a_warning`]
/// in the world `frame` (`k` 1 the far one).
fn assert_past_the_axis(frame: &Frame, k: usize, [big, r]: [f64; 2], e: f64, angle: f64) {
    let what = format!("frame {k}, bend {angle} R{big} r{r} past by {e:e}");
    let made =
        touching_made_in(frame, [big, r], e, angle).unwrap_or_else(|x| panic!("{what}: {x:?}"));
    // the half turn in the far frame leaves its spindle wall's `LoopsCross` undecided (PF3541:
    // read along the wall's normal, the meridians lie in one plane through it, so the frame
    // across the face cannot bound their crossings there)
    if k == 1 && (angle - PI).abs() < 1e-3 {
        assert_full_but_pf3541(&made.body, &what);
    } else {
        assert_full(&made.body, &what);
    }
    assert_removed_as_warned(&made, &what);
    let bound: f64 = made.body.removed().iter().map(|r| r.bound).sum();
    let v = measure_to(&made.body, 1e-13).unwrap().volume;
    let want = past_axis_truth(r, e, angle);
    // the measure rounds at the frame's offset, not the body's size: at least 1e-12 mm^3
    // (R3 r0.1 in the far frame reads 8e-13 off, as main's builds there do)
    assert!(
        (v - want).abs() <= bound + 1e-12 * want.max(1.0),
        "{what}: {v} vs {want}, bound {bound}"
    );
    // the bound is the sliver's, not the tube's
    assert!(bound <= 100.0 * e * want / r, "{what}: bound {bound}");
}

/// PF3400 fix round (sweep-bend-review-1 FIX 2): the lens past a lone bend's axis on a
/// mirrored bend (the centre at `-x`, the axis `-y`, the circle at `-(big - r + e)` and
/// starting on its side away from the axis). The far side's cut there comes back empty, and
/// the record read only vertices past the axis: `Collapsed`, bound 0, while the lens lost
/// 6e-14 to 3.7e-13 mm^3. It now bounds a curve by its box past the axis
/// (`bent::dropped`): every record `Collapsed` or `Opened`, warned, the volume within the
/// records' bound of the truth ([`past_axis_truth`]).
#[test]
fn a_circle_past_a_mirrored_lone_bend_s_axis_records_its_lens() {
    for [big, r] in [[2.0, 1.0], [100.0, 5.0]] {
        for angle in [0.3, FRAC_PI_2, 2.4, PI] {
            for e in [1e-9, 1e-7, 5e-6] {
                let what = format!("mirrored bend {angle} R{big} r{r} past by {e:e}");
                let arc = Piece::Arc {
                    centre: p3(-big, 0.0, 0.0),
                    axis: unit(0.0, -1.0, 0.0),
                    start: Point3::ORIGIN,
                    angle,
                };
                let made = sweep(
                    &region(&[vec![circle([-(big - r + e), 0.0], r, true)]]),
                    &plain(),
                    &path(&[arc]),
                    &PLAIN,
                    &mut PlainCx::new().cx(&doc()),
                )
                .unwrap_or_else(|x| panic!("{what}: {x:?}"));
                assert_full(&made.body, &what);
                assert_removed_as_warned(&made, &what);
                let bound: f64 = made.body.removed().iter().map(|r| r.bound).sum();
                let v = measure_to(&made.body, 1e-13).unwrap().volume;
                let want = past_axis_truth(r, e, angle);
                let lost = want - v;
                assert!(
                    lost.abs() <= bound + 1e-12 * want.max(1.0),
                    "{what}: lost {lost:e}, bound {bound:e}"
                );
                assert!(bound > 0.0, "{what}: a lens lost with no bound");
            }
        }
    }
}

/// The volume a circle of radius `r` whose centre is `r - e` from a lone bend's axis sweeps
/// turned through `angle`, its lens past the axis kept: Pappus over the circle, the lens
/// (moment `M` about the axis) counted once more to a half turn, `angle (pi r^2 (r - e) + 2
/// M)`, and past one, where the lens's sweep lies inside the near side's over `2 (angle -
/// pi)` of its turn (PF3544: its first and last `angle - pi`), `angle pi r^2 (r - e) + 2 pi
/// M` (the pin's volume to 1e-15 at 1.5 pi and 5.5 past by 0.1; `(angle + pi) M` before,
/// under the bound where the lens is this small). `M` by the midpoint rule over 20000 strips across the
/// lens (its integrand is smooth but at the circle's tip, where it vanishes as a square root).
fn past_axis_truth(r: f64, e: f64, angle: f64) -> f64 {
    let n = 20_000;
    let h = e / f64::from(n);
    let c = r - e;
    let m: f64 = (0..n)
        .map(|i| {
            let x = -e + (f64::from(i) + 0.5) * h;
            -x * 2.0 * (r * r - (x - c) * (x - c)).max(0.0).sqrt() * h
        })
        .sum();
    let pappus = angle * PI * r * r * c;
    if angle <= PI {
        pappus + 2.0 * angle * m
    } else {
        pappus + TAU * m
    }
}

/// PF3569 fix round (rim-review-1): past the axis by more than about half the zone, a half
/// turn's two coplanar caps each held the profile circle's lens past the axis and crossed
/// by about `2 e` (`FacesCross` from 6e-6; main refused, `NeedsFit`). The caps now hold
/// the circle cut along the axis (PF3400), so they meet only along it. Past by 9e-6 and
/// 9.99e-6 (under the zone 1e-5), a half turn and a turn a hair either side of it (`pi -+
/// 1e-6`, the caps a hair off coplanar), plain and far frames, three sizes: built, Full clean
/// (the far half turns leave the spindle wall's `LoopsCross` undecided at most, PF3541),
/// warned, the volume within the records' bound of the truth.
#[test]
fn a_half_turn_past_the_axis_near_the_zone_has_caps_meeting_only_at_it() {
    let far = Frame::new(
        p3(137.0, 251.0, -93.0),
        Vec3::new(-0.3, 0.7, 0.2),
        Vec3::new(1.0, 1.0, 0.0),
    )
    .unwrap();
    for (k, frame) in [plain(), far].iter().enumerate() {
        for [big, r] in [[2.0, 1.0], [100.0, 5.0], [3.0, 0.1]] {
            for angle in [PI, PI - 1e-6, PI + 1e-6] {
                for e in [9e-6, 9.99e-6] {
                    assert_past_the_axis(frame, k, [big, r], e, angle);
                }
            }
        }
    }
}

/// PF3570 (rim-review-1, PF3539(1)): a half turn then a sharp corner (the line leaving
/// across the bend's plane) goes through `cornered::swept`, whose warnings are mapped through
/// the mitre cuts and the unions. Far frame, R100 r5 short of the axis by 1e-9 and past it by
/// 1e-9 and 1e-7: Full clean, each record warned once on a live entity of the united body
/// (main before PF3539: none warned). R3 r0.1 past by 1e-9 and 1e-7: the same records and
/// warnings, Full clean too (a cap `LoopsCross` was left undecided for precision before
/// PF3541).
#[test]
fn a_half_turn_then_a_sharp_corner_warns_what_it_removed() {
    let far = Frame::new(
        p3(137.0, 251.0, -93.0),
        Vec3::new(-0.3, 0.7, 0.2),
        Vec3::new(1.0, 1.0, 0.0),
    )
    .unwrap();
    let cases = [
        ([100.0, 5.0], -1e-9),
        ([100.0, 5.0], 1e-9),
        ([100.0, 5.0], 1e-7),
        ([3.0, 0.1], 1e-9),
        ([3.0, 0.1], 1e-7),
    ];
    for ([big, r], e) in cases {
        let what = format!("half turn R{big} r{r} by {e:e}, then a corner");
        let l = 3.0 * big + 10.0;
        let made = touching_then_made_in(&far, [big, r], e, PI, Some(Vec3::new(l, -l, 0.0)))
            .unwrap_or_else(|x| panic!("{what}: {x:?}"));
        assert_full(&made.body, &what);
        assert!(
            made.faces
                .warnings
                .iter()
                .any(|w| w.kind == WarningKind::CornerCutFlat { corner: 0 }),
            "{what}"
        );
        assert_removed_as_warned(&made, &what);
    }
}

/// A bend of `theta` (radius 2 about `+y`) with a stretch of 10 along its tangent after it
/// (`bend_first`) or before it.
fn bend_and_stretch(theta: f64, bend_first: bool) -> Vec<Piece> {
    let y = unit(0.0, 1.0, 0.0);
    if bend_first {
        let end = p3(2.0 - 2.0 * fmath::cos(theta), 0.0, 2.0 * fmath::sin(theta));
        let tangent = Vec3::new(fmath::sin(theta), 0.0, fmath::cos(theta));
        vec![
            Piece::Arc {
                centre: p3(2.0, 0.0, 0.0),
                axis: y,
                start: Point3::ORIGIN,
                angle: theta,
            },
            line(end, end + tangent * 10.0),
        ]
    } else {
        vec![
            line(Point3::ORIGIN, p3(0.0, 0.0, 10.0)),
            Piece::Arc {
                centre: p3(2.0, 0.0, 10.0),
                axis: y,
                start: p3(0.0, 0.0, 10.0),
                angle: theta,
            },
        ]
    }
}

/// The 6 x 6 square reaching `e` past (short of, `e < 0`) the axis of a bend of `theta`
/// with a stretch of 10 at its other end, swept: the result, and the truth. The side past the
/// axis sweeps round inside the stretch (turned at most a half turn), so the swept set is the
/// near side's sector and the stretch: `3 theta (r1^2 - r0^2) + 6 x 6 x 10`, `r1 = 6 - e`,
/// `r0 = max(-e, 0)`.
fn capped_square(
    e: f64,
    theta: f64,
    bend_first: bool,
) -> (Result<scx_make::Made<SweepFaces>, MakeError>, f64) {
    let a = 2.0 + e;
    let sq = polygon(&[[a - 6.0, -3.0], [a, -3.0], [a, 3.0], [a - 6.0, 3.0]]);
    let made = sweep(
        &region(&[sq]),
        &plain(),
        &path(&bend_and_stretch(theta, bend_first)),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    );
    let (r1, r0) = (6.0 - e, (-e).max(0.0));
    (made, 3.0 * theta * (r1 * r1 - r0 * r0) + 360.0)
}

/// A disc of radius 3 with a hole of radius 0.8, swept round a quarter bend whose axis is 2 from
/// the path and runs through the disc. Where the hole touches the axis the cut along it pinches
/// the piece on the path's side: turned, its walls would touch, so the sweep is refused by name.
/// With the hole on the far side of the path it is clear of the axis, and is built.
#[test]
fn a_hole_touching_a_bends_axis_is_refused() {
    let made = |x: f64| {
        sweep(
            &region(&[
                vec![circle([0.0, 0.0], 3.0, true)],
                vec![circle([x, 0.0], 0.8, false)],
            ]),
            &plain(),
            &path(&[Piece::Arc {
                centre: p3(2.0, 0.0, 0.0),
                axis: UnitVec3::Y,
                start: Point3::ORIGIN,
                angle: FRAC_PI_2,
            }]),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        )
    };
    let clear = made(-1.2).unwrap();
    assert_full(&clear.body, "clear of the axis");
    let touching = made(1.2);
    assert!(
        matches!(
            touching,
            Err(MakeError::Unsupported(Unsupported::BendCut(
                scx_planar::RegionBooleanError::Pinched
            )))
        ),
        "{:?}",
        touching.map(|m| m.body.faces().len())
    );
}

/// PF3340: the 6 x 6 square within the corner band about the axis of a quarter bend (radius
/// 2) with a cap at one end and a stretch at the other, both orders, `e` from 1e-3 past the
/// axis to 1e-3 short of it. The stretch's wall by the vertex is parallel to the cap, `|e|`
/// apart, so the truth has a step between them that turning the vertex in place collapses:
/// from the zone on the bend sweeps by sides past the axis and as it lies short of it,
/// exactly; under the zone the vertex turns in place between the cap's plane and the wall,
/// `|e| / 2` from each, recorded and warned, the body within the records' bound of the truth.
/// Every body Full clean with nothing undecided and testkit clean. Exactly at the zone past
/// the axis the side past it is a strip the resolution wide whose cap edges are not provably
/// longer: undecided by name, as a lone bend's is. Before, main refused `Defect(Pcurve)`
/// (`OffSurface` or `NeedsFit`) from about half the zone to the pin's band `1.41e-5`.
#[test]
fn a_square_within_the_band_about_a_bend_capped_at_one_end_is_the_truth() {
    let zone = doc().resolution().zone().mm();
    for bend_first in [true, false] {
        for e in [
            1e-3, 1e-4, 2e-5, 1.4e-5, 1.2e-5, 1.01e-5, 1e-5, 9e-6, 7e-6, 5e-6, 1e-6, 1e-7, 1e-9,
            0.0, -1e-9, -1e-7, -1e-6, -5e-6, -7e-6, -9e-6, -1e-5, -1.01e-5, -1.2e-5, -1.4e-5,
            -1e-4, -1e-3,
        ] {
            let what = format!("bend first {bend_first}, e = {e:e}");
            let (made, truth) = capped_square(e, FRAC_PI_2, bend_first);
            if e == zone {
                assert!(
                    matches!(
                        made,
                        Err(MakeError::Unsupported(Unsupported::BendCut(
                            scx_planar::RegionBooleanError::Undecided
                        )))
                    ),
                    "{what}: {made:?}"
                );
                continue;
            }
            let m = made.unwrap_or_else(|err| panic!("{what}: {err:?}"));
            let (b, faces) = (m.body, m.faces);
            assert_full(&b, &what);
            let bad = violations(&b.edit(), Tolerance::default());
            assert!(bad.is_empty(), "{what}: {bad:?}");
            assert_caps(&b, &faces, &what);
            let bound: f64 = b.removed().iter().map(|r| r.bound).sum();
            let mass = measure_to(&b, 1e-13).unwrap();
            let off = (mass.volume - truth).abs();
            if e.abs() < zone && e != 0.0 {
                assert_eq!(b.removed().len(), 2, "{what}");
                assert_eq!(faces.warnings.len(), 2, "{what}: {:?}", faces.warnings);
                assert!(
                    off <= bound + mass.error.volume,
                    "{what}: volume {} vs {truth} (off {off:e}, bound {bound:e})",
                    mass.volume
                );
            } else {
                assert!(b.removed().is_empty(), "{what}: {:?}", b.removed());
                assert!(faces.warnings.is_empty(), "{what}: {:?}", faces.warnings);
                assert!(
                    off <= mass.error.volume,
                    "{what}: volume {} vs {truth} (off {off:e}, measured to {:e})",
                    mass.volume,
                    mass.error.volume
                );
            }
        }
    }
}

/// PF3340: a bend capped at one end turning little turns its vertex in place where the
/// vertex's turn moves it less than the zone (`walls::band`): turning 0.2 rad, the square
/// reaching up to the pin's band past or short of the axis (`1.41e-5` at radius 2) turns its vertex in
/// place, the step it collapses `e sin 0.2` thin, recorded and warned, Full and testkit clean
/// within the records' bound of the truth, as main built it (the exact routes would refuse:
/// the side past the axis turns less than the resolution, and the inner wall's edges short of
/// it are shorter than it). Turning three-eighths of a turn, `5e-6` past or short, the vertex
/// stands where the cap's plane meets the stretch's wall (PF3822): built, where main's
/// vertex stood `2.4 |e|` off the cap (`Defect(Pcurve(OffSurface))`).
#[test]
fn a_bend_capped_at_one_end_turns_in_place_only_under_the_zone() {
    for (theta, es) in [
        (
            0.2,
            &[1.4e-5, 1.2e-5, 1e-5, 5e-6, -5e-6, -1e-5, -1.2e-5, -1.4e-5][..],
        ),
        (0.75 * PI, &[5e-6, -5e-6][..]),
    ] {
        for bend_first in [true, false] {
            for &e in es {
                let what = format!("theta {theta}, bend first {bend_first}, e = {e:e}");
                let (made, truth) = capped_square(e, theta, bend_first);
                let m = made.unwrap_or_else(|err| panic!("{what}: {err:?}"));
                assert_recorded(
                    &m.body,
                    &m.faces,
                    truth,
                    scx_brep::op::Removal::Collapsed,
                    &what,
                );
            }
        }
    }
}

/// PF3350: what a sweep says of its result reaches a caller that holds it as a
/// [`scx_brep::op::Outcome`]: every warning its record holds (each feature left out, each
/// corner built as its runs' union), one `FeatureRemoved` per record on the body, and the
/// body's own Sampled records.
fn assert_reaches_the_caller(made: &scx_make::Made<SweepFaces>, what: &str) {
    let out: &dyn scx_brep::op::Outcome = made;
    let got = out.warnings();
    let removed = |ws: &[scx_brep::op::Warning]| {
        ws.iter()
            .filter(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }))
            .count()
    };
    assert!(removed(&got) > 0, "{what}: {got:?}");
    assert_eq!(
        removed(&got),
        removed(&made.faces.warnings),
        "{what}: {got:?}"
    );
    for w in &made.faces.warnings {
        assert!(got.contains(w), "{what}: {w:?} not in {got:?}");
    }
    for w in scx_brep::op::sampled_warnings(&made.body) {
        assert!(got.contains(&w), "{what}: {w:?} not in {got:?}");
    }
    assert!(got.is_sorted(), "{what}: {got:?}");
}

/// PF3350, the walls route (PF3345): a square whose corners turn in place on a lone bend's
/// axis (`1e-6` past it, under the zone) collapses the strip past it; the two warnings reach
/// the caller through `Outcome::warnings`.
#[test]
fn a_turned_vertex_s_removal_reaches_the_caller() {
    let a = 2.0 + 1e-6;
    let sq = polygon(&[[a - 6.0, -3.0], [a, -3.0], [a, 3.0], [a - 6.0, 3.0]]);
    let made = sweep(
        &region(&[sq]),
        &plain(),
        &path(&bent(0.0, 2.0, 0.0)[1..]),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(made.body.removed().len(), 2);
    assert_reaches_the_caller(&made, "square past the axis by 1e-6");
}

/// PF3350, the horn snap (PF3346): a half turn of a circle short of the axis by `5e-6`
/// snaps to the horn torus; its `Collapsed` warning reaches the caller.
#[test]
fn a_horn_snap_s_removal_reaches_the_caller() {
    let made = touching_made_in(&plain(), [2.0, 1.0], -5e-6, PI).unwrap();
    assert_reaches_the_caller(&made, "half turn R2 r1 short by 5e-6");
}

/// PF3350, by sides (module `bent`): a fin past a lone bend's axis thinner than the
/// resolution is opened; its warning reaches the caller.
#[test]
fn a_fin_s_removal_by_sides_reaches_the_caller() {
    let a = 0.5 + 1.01e-5;
    let sq = polygon(&[[a - 6.0, -3.0], [a, -3.0], [a, 3.0], [a - 6.0, 3.0]]);
    let made = sweep(
        &region(&[sq]),
        &plain(),
        &path(&lone_arc(0.5, 1.0)),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_reaches_the_caller(&made, "fin past by 1.01e-5");
}

/// PF3350, the cornered route (PF3539): a half turn then a sharp corner; the removals the
/// runs' sweeps warned, mapped through the cuts and unions, reach the caller.
#[test]
fn a_cornered_sweep_s_removal_reaches_the_caller() {
    let far = Frame::new(
        p3(137.0, 251.0, -93.0),
        Vec3::new(-0.3, 0.7, 0.2),
        Vec3::new(1.0, 1.0, 0.0),
    )
    .unwrap();
    let l = 310.0;
    let made =
        touching_then_made_in(&far, [100.0, 5.0], 1e-7, PI, Some(Vec3::new(l, -l, 0.0))).unwrap();
    assert_reaches_the_caller(&made, "half turn then a corner");
}

/// PF3822: a bend capped at one end turning `theta` (not a quarter turn), the square within
/// the zone of its axis past or short of it, both orders. The cap's plane and the stretch's
/// wall by the vertex meet at one point, `e / cos theta` from the axis along the cap: the
/// vertex stands there, exact on both, so the collapsed step is recorded and warned and the
/// body is Full and testkit clean within the records' bound of the truth. Before, the vertex
/// stood between them with equal misses, `e tan(theta / 2) / (1 + tan(theta / 2))`, past the
/// writer's approximation from about `0.55 e`: three-eighths of a turn at `9e-6`, 2 rad at
/// `9e-6` and 2.8 rad at `7e-6` refused `Defect(Pcurve(NeedsFit))`. Near a quarter turn
/// (1.5 rad) the meeting lies far off (`14 e` from the axis) and the vertex keeps standing
/// between them; 1 rad at the zone and just inside the band builds either way.
#[test]
fn a_bend_capped_at_one_end_turns_its_vertex_onto_the_caps_plane_and_the_wall() {
    let zone = doc().resolution().zone().mm();
    for (theta, es) in [
        (0.75 * PI, &[9e-6, -9e-6][..]),
        (2.0, &[9e-6, -9e-6][..]),
        (2.8, &[9e-6, 7e-6, -7e-6, -9e-6][..]),
        (1.0, &[zone, 1.01e-5, -zone, -1.01e-5][..]),
        (1.5, &[9e-6, -9e-6][..]),
    ] {
        for bend_first in [true, false] {
            for &e in es {
                let what = format!("theta {theta}, bend first {bend_first}, e = {e:e}");
                let (made, truth) = capped_square(e, theta, bend_first);
                let m = made.unwrap_or_else(|err| panic!("{what}: {err:?}"));
                assert_eq!(m.body.removed().len(), 2, "{what}");
                if bend_first && theta != 1.5 {
                    // the cap on `z = 0`, the axis `x = 2` on it: the vertex where the wall
                    // meets it, both of its places' corners
                    let x = p3(2.0 + e / fmath::cos(theta), 3.0, 0.0);
                    let met = m.body.vertices().filter(|v| {
                        let q = v.point();
                        (q.x - x.x).abs() <= 1e-12
                            && (q.y.abs() - 3.0).abs() <= 1e-12
                            && q.z.abs() <= 1e-12
                    });
                    assert_eq!(met.count(), 2, "{what}");
                }
                assert_recorded(
                    &m.body,
                    &m.faces,
                    truth,
                    scx_brep::op::Removal::Collapsed,
                    &what,
                );
            }
        }
    }
}

/// A stretch of 10 along `+z`, a bend of `theta` and radius `rho` about `+y` (centre
/// `(rho, 0, 10)`), and a stretch of 10 along the bend's end tangent.
fn stretch_bend_stretch(rho: f64, theta: f64) -> Vec<Piece> {
    let end = p3(
        rho - rho * fmath::cos(theta),
        0.0,
        10.0 + rho * fmath::sin(theta),
    );
    let tangent = Vec3::new(fmath::sin(theta), 0.0, fmath::cos(theta));
    vec![
        line(Point3::ORIGIN, p3(0.0, 0.0, 10.0)),
        Piece::Arc {
            centre: p3(rho, 0.0, 10.0),
            axis: unit(0.0, 1.0, 0.0),
            start: p3(0.0, 0.0, 10.0),
            angle: theta,
        },
        line(end, end + tangent * 10.0),
    ]
}

/// The 6 x 6 square reaching `e` past (short of, `e < 0`) the axis of [`stretch_bend_stretch`],
/// swept: the result, and the truth. Short of the axis the stretches and the bend's sector
/// meet only on its end planes: `3 theta (r1^2 - e^2) + 720`, `r1 = 6 - e`. Past it the side
/// past the axis sweeps round inside the stretches, whose strips past the axis overlap in the
/// kite between the axis and the walls' meeting, `e^2 tan(theta / 2)` across, 6 high:
/// `3 theta r1^2 + 720 - 6 e^2 tan(theta / 2)`.
fn walled_square(
    e: f64,
    rho: f64,
    theta: f64,
) -> (Result<scx_make::Made<SweepFaces>, MakeError>, f64) {
    let a = rho + e;
    let sq = polygon(&[[a - 6.0, -3.0], [a, -3.0], [a, 3.0], [a - 6.0, 3.0]]);
    let made = sweep(
        &region(&[sq]),
        &plain(),
        &path(&stretch_bend_stretch(rho, theta)),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    );
    let r1 = 6.0 - e;
    let truth = if e > 0.0 {
        3.0 * theta * r1 * r1 + 720.0 - 6.0 * e * e * fmath::tan(0.5 * theta)
    } else {
        3.0 * theta * (r1 * r1 - e * e) + 720.0
    };
    (made, truth)
}

/// PF3371: the 6 x 6 square about the axis of a quarter bend between two stretches, radius 2
/// and 1000 (the pin's corner band `zone_for_size(radius) √2` is 1.41 and 14.1 zones), `e`
/// from 1.3e-4 past the axis to 1.3e-4 short of it. Short of the axis, turned in place, the
/// vertex moves to the walls' meeting, `|e|` from its places, filling the crease (`0.41 |e|`
/// thick): from the zone on, the bend sweeps on its true arc, exactly the truth with nothing
/// recorded; under the zone the vertex turns in place, recorded and warned, within the
/// records' bound of the truth. Past the axis the stretches are mitred at the section's true
/// corner whatever the reach (row `PF5371`), exactly the truth. Every body Full and testkit clean. Before, main turned every vertex within the pin's band in place,
/// collapsing up to `5.8e-5` (radius 1000) of the crease short of the axis, recorded against
/// ruling (e).
#[test]
fn a_square_about_a_bend_between_stretches_turns_in_place_only_under_the_zone() {
    let zone = doc().resolution().zone().mm();
    for rho in [2.0, 1000.0] {
        for e in [
            1.3e-4, 5e-5, 2e-5, 1.4e-5, 1.2e-5, 1.01e-5, 9e-6, 5e-6, 1e-6, 0.0, -1e-6, -5e-6,
            -9e-6, -1.01e-5, -1.2e-5, -1.4e-5, -2e-5, -5e-5, -1.3e-4,
        ] {
            let what = format!("radius {rho}, e = {e:e}");
            let (made, truth) = walled_square(e, rho, FRAC_PI_2);
            let m = made.unwrap_or_else(|err| panic!("{what}: {err:?}"));
            let (b, faces) = (m.body, m.faces);
            let in_place = e < 0.0 && -e < zone;
            if in_place {
                assert_recorded(&b, &faces, truth, scx_brep::op::Removal::Collapsed, &what);
                continue;
            }
            assert_full(&b, &what);
            let bad = violations(&b.edit(), Tolerance::default());
            assert!(bad.is_empty(), "{what}: {bad:?}");
            // on the axis (`e = 0`) the vertex's move is its places' rounding, recorded or not
            let bound: f64 = b.removed().iter().map(|r| r.bound).sum();
            if e != 0.0 {
                assert!(b.removed().is_empty(), "{what}: {:?}", b.removed());
                assert!(faces.warnings.is_empty(), "{what}: {:?}", faces.warnings);
            }
            let mass = measure_to(&b, 1e-13).unwrap();
            let off = (mass.volume - truth).abs();
            assert!(
                off <= bound + mass.error.volume,
                "{what}: volume {} vs {truth} (off {off:e}, measured to {:e})",
                mass.volume,
                mass.error.volume
            );
        }
    }
}

/// PF3371: a bend between two stretches turning little keeps the pin's band where the
/// vertex's move to the walls' meeting, `|e| tan(theta / 2)`, stays under the zone: turning
/// 0.05 rad at radius 1000, the square reaching up to 1.3e-4 short of the axis turns its vertex
/// in place (moved at most 3.3e-6), recorded and warned, Full and testkit clean within the
/// records' bound of the truth. Reaching past it, its stretches are mitred (row `PF5371`),
/// exactly the truth.
#[test]
fn a_bend_between_stretches_turning_little_keeps_the_pins_band() {
    for e in [1.3e-4, 5e-5, 2e-5, -2e-5, -5e-5, -1.3e-4] {
        let what = format!("e = {e:e}");
        let (made, truth) = walled_square(e, 1000.0, 0.05);
        let m = made.unwrap_or_else(|err| panic!("{what}: {err:?}"));
        if e > 0.0 {
            assert_exact(&m.body, &m.faces, truth, &what);
            continue;
        }
        assert_recorded(
            &m.body,
            &m.faces,
            truth,
            scx_brep::op::Removal::Collapsed,
            &what,
        );
    }
}

/// A path drawn by turning: from the origin along `+z`, each step a line of its length or an
/// arc of radius `rho` about `+y` turning its angle (towards `+x`).
fn turtle(rho: f64, steps: &[(bool, f64)]) -> Vec<Piece> {
    let mut pos = Point3::ORIGIN;
    let mut phi: f64 = 0.0;
    let mut out = Vec::new();
    for &(arc, v) in steps {
        if arc {
            let centre = pos + Vec3::new(fmath::cos(phi), 0.0, -fmath::sin(phi)) * rho;
            out.push(Piece::Arc {
                centre,
                axis: unit(0.0, 1.0, 0.0),
                start: pos,
                angle: v,
            });
            phi += v;
            pos = centre + Vec3::new(-fmath::cos(phi), 0.0, fmath::sin(phi)) * rho;
        } else {
            let to = pos + Vec3::new(fmath::sin(phi), 0.0, fmath::cos(phi)) * v;
            out.push(line(pos, to));
            pos = to;
        }
    }
    out
}

/// The rounded square of side 20 between its quarter bends of radius `rho`, closed: from a
/// side's start, or (`mid`) from halfway round a bend, the path's first and last pieces then
/// the two halves of one bend (their centres made apart, about 6e-15).
fn rounded_square(rho: f64, mid: bool) -> Vec<Piece> {
    use core::f64::consts::FRAC_PI_4;
    let (l, q) = (20.0, FRAC_PI_2);
    if mid {
        turtle(
            rho,
            &[
                (true, FRAC_PI_4),
                (false, l),
                (true, q),
                (false, l),
                (true, q),
                (false, l),
                (true, q),
                (false, l),
                (true, FRAC_PI_4),
            ],
        )
    } else {
        turtle(
            rho,
            &[
                (false, l),
                (true, q),
                (false, l),
                (true, q),
                (false, l),
                (true, q),
                (false, l),
                (true, q),
            ],
        )
    }
}

/// The square `6 x (y1 - y0)` reaching `e` past (short of, `e < 0`) the bends' axes of
/// `pieces`, swept along them.
fn swept_square(
    pieces: &[Piece],
    rho: f64,
    e: f64,
    (y0, y1): (f64, f64),
) -> Result<scx_make::Made<SweepFaces>, MakeError> {
    let a = rho + e;
    let sq = polygon(&[[a - 6.0, y0], [a, y0], [a, y1], [a - 6.0, y1]]);
    sweep(
        &region(&[sq]),
        &plain(),
        &path(pieces),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
}

/// stretch-band-review-1: the rounded square of [`rounded_square`] (from a side's start and
/// from halfway round a bend), the square (6 high and placed even or 2 / 4 about the path)
/// reaching `e` past the bends' axes, `e` over the zone and within the pin's band (radius 2:
/// 1.2e-5; radius 1000: 1.2e-5 to 1e-4). Past the axis each bend's stretches are mitred at the
/// section's true corner (row `PF5371`): Full and testkit clean, nothing left out, the truth,
/// `h (24 l + pi (6 - e)^2 - 4 e^2)` (each bend's sector less the stretches'
/// overlap past the axis, `e^2 tan(pi / 4)` across). Before this fix the walls' band past the
/// axis was the zone, and every one refused (`TightArc`).
#[test]
fn a_closed_path_past_its_bends_axes_is_mitred_within_the_pins_band() {
    for rho in [2.0, 1000.0] {
        let es: &[f64] = if rho < 10.0 {
            &[1.2e-5]
        } else {
            &[1.2e-5, 5e-5, 1e-4]
        };
        for &e in es {
            for mid in [false, true] {
                for (y0, y1) in [(-3.0, 3.0), (-2.0, 4.0)] {
                    let what = format!("radius {rho}, e = {e:e}, mid {mid}, y {y0}..{y1}");
                    let m = swept_square(&rounded_square(rho, mid), rho, e, (y0, y1))
                        .unwrap_or_else(|err| panic!("{what}: {err:?}"));
                    let r1 = 6.0 - e;
                    let truth = (y1 - y0) * (24.0 * 20.0 + PI * r1 * r1 - 4.0 * e * e);
                    if mid {
                        // the bend the path starts in is two arcs, neither between two
                        // stretches, and turns in place beside three mitred ones
                        assert_full(&m.body, &what);
                        let bad = violations(&m.body.edit(), Tolerance::default());
                        assert!(bad.is_empty(), "{what}: {bad:?}");
                        let bound: f64 = m.body.removed().iter().map(|r| r.bound).sum();
                        let mass = measure_to(&m.body, 1e-13).unwrap();
                        let off = (mass.volume - truth).abs();
                        assert!(
                            off <= bound + mass.error.volume + 1e-12 * truth,
                            "{what}: off {off:e}, bound {bound:e}"
                        );
                        continue;
                    }
                    assert_exact(&m.body, &m.faces, truth, &what);
                }
            }
        }
    }
}

/// stretch-band-review-1 F3: the rounded square of [`rounded_square`] from halfway round a
/// bend, its first and last pieces that bend's two halves (centres about 6e-15 apart), and
/// from a side's start, the square reaching `|e|` short of the bends' axes. The halves are
/// one bend turning a quarter, whose band short of the axis is the zone where its pieces'
/// inner edges stand: at 1.4e-5 each half's inner edge (chord `2 |e| sin(pi / 8)`, 1.07e-5)
/// is wider than the zone, so the bend sweeps on its true arc as the path started on a side
/// does: Full and testkit clean, nothing recorded, the truth
/// `6 (24 l + pi ((6 + |e|)^2 - e^2))` (each bend's sector of the annulus between the axis's
/// reach and the outside). Before, each half kept the band of an eighth turn (2.4 zones) and
/// turned its vertex in place. At 1.2e-5 a half's inner edge (9.2e-6) is under the zone and
/// could not stand (`ShortPiece`): the halves turn in place as main built them, recorded,
/// within the records' bound of the truth, while the side-started path's whole quarter bend
/// sweeps on its true arc.
#[test]
fn a_closed_path_starting_mid_bend_reads_the_bend_whole() {
    for rho in [2.0, 1000.0] {
        for e in [-1.4e-5, -1.2e-5] {
            for mid in [false, true] {
                let what = format!("radius {rho}, e = {e:e}, mid {mid}");
                let m = swept_square(&rounded_square(rho, mid), rho, e, (-3.0, 3.0))
                    .unwrap_or_else(|err| panic!("{what}: {err:?}"));
                let r1 = 6.0 - e;
                let truth = 6.0 * (24.0 * 20.0 + PI * (r1 * r1 - e * e));
                let b = m.body;
                if mid && e > -1.3e-5 {
                    assert_recorded(&b, &m.faces, truth, scx_brep::op::Removal::Collapsed, &what);
                    continue;
                }
                assert_full(&b, &what);
                let bad = violations(&b.edit(), Tolerance::default());
                assert!(bad.is_empty(), "{what}: {bad:?}");
                assert!(b.removed().is_empty(), "{what}: {:?}", b.removed());
                assert!(
                    m.faces.warnings.is_empty(),
                    "{what}: {:?}",
                    m.faces.warnings
                );
                let mass = measure_to(&b, 1e-13).unwrap();
                let off = (mass.volume - truth).abs();
                assert!(
                    off <= mass.error.volume,
                    "{what}: volume {} vs {truth} (off {off:e}, measured to {:e})",
                    mass.volume,
                    mass.error.volume
                );
            }
        }
    }
}

/// stretch-band-review-1: a whole turn about one axis, closed (a torus), the square (placed
/// even or 2 / 4 about the path) reaching `e` past or short of the axis, `|e|` over the zone
/// and within the pin's band (radius 2: 1.2e-5; radius 1000: 1.2e-5 to 1e-4). No stretch
/// stands either side and the vertex keeps its place: the pin's band both sides, so the
/// vertex turns in place as main built it, Full and testkit clean: past the axis the volume
/// within the records' bound of the truth `pi (6 - e)^2 h`; short of it the turned vertex
/// closes the tube's hole of radius `|e|` and nothing is recorded, as on main, the body
/// `pi (6 - e)^2 h` against the truth's `pi ((6 - e)^2 - e^2) h` (the pin's band filling a
/// hole above the resolution unrecorded: left as main has it, PF3851). Before this fix the
/// run's band was the zone, and every one refused (`TightArc`).
#[test]
fn a_whole_turn_keeps_the_pins_band_both_sides() {
    for rho in [2.0, 1000.0] {
        let es: &[f64] = if rho < 10.0 {
            &[1.2e-5, -1.2e-5]
        } else {
            &[1.2e-5, -1.2e-5, 5e-5, -5e-5, 1e-4, -1e-4]
        };
        let pieces = [Piece::Arc {
            centre: p3(rho, 0.0, 0.0),
            axis: unit(0.0, 1.0, 0.0),
            start: Point3::ORIGIN,
            angle: TAU,
        }];
        for &e in es {
            for (y0, y1) in [(-3.0, 3.0), (-2.0, 4.0)] {
                let what = format!("radius {rho}, e = {e:e}, y {y0}..{y1}");
                let m = swept_square(&pieces, rho, e, (y0, y1))
                    .unwrap_or_else(|err| panic!("{what}: {err:?}"));
                let b = m.body;
                assert_full(&b, &what);
                let bad = violations(&b.edit(), Tolerance::default());
                assert!(bad.is_empty(), "{what}: {bad:?}");
                // the hole short of the axis closed, as on main
                let r1 = 6.0 - e;
                let truth = PI * r1 * r1 * (y1 - y0);
                let bound: f64 = b.removed().iter().map(|r| r.bound).sum();
                let mass = measure_to(&b, 1e-13).unwrap();
                let off = (mass.volume - truth).abs();
                assert!(
                    off <= bound + mass.error.volume,
                    "{what}: volume {} vs {truth} (off {off:e}, bound {bound:e})",
                    mass.volume
                );
            }
        }
    }
}

/// PF3850: the square past the bends' axes of a closed path with no corner, by more than the
/// pin's band (radius 2: 1.41e-5): the rounded square of [`rounded_square`] (from a side's
/// start and from halfway round a bend, its first and last pieces that bend's halves) and a
/// whole turn, the square 6 high placed even or 2 / 4 about the path, so its sides each way
/// across the path differ (6 - e inside, e outside). SolidCraft's `swept_run` sweeps every such
/// bend by sides, whatever the section, and builds each one exactly; the sides and stretches
/// are the swept point set round a path with no corner, so scx does too: Full and testkit
/// clean, nothing recorded, the truth `h (24 l + pi (6 - e)^2 - 4 e^2)` (rounded square) and
/// `pi (6 - e)^2 h` (whole turn, the far side's tube inside the near side's disc), as the pin
/// gives them. Before, a section not mirrored about the path, a path started on a bend and
/// a whole turn were each left to the walls, which refused them (`TightArc`).
#[test]
fn a_closed_path_past_its_bends_axes_beyond_the_pins_band_sweeps_by_sides() {
    let rho = 2.0;
    let whole = [Piece::Arc {
        centre: p3(rho, 0.0, 0.0),
        axis: unit(0.0, 1.0, 0.0),
        start: Point3::ORIGIN,
        angle: TAU,
    }];
    for e in [5e-5, 1e-4] {
        let r1 = 6.0 - e;
        for (y0, y1) in [(-3.0, 3.0), (-2.0, 4.0)] {
            let h = y1 - y0;
            let paths = [
                (
                    "side",
                    rounded_square(rho, false),
                    h * (480.0 + PI * r1 * r1 - 4.0 * e * e),
                ),
                (
                    "mid",
                    rounded_square(rho, true),
                    h * (480.0 + PI * r1 * r1 - 4.0 * e * e),
                ),
                ("whole", whole.to_vec(), PI * r1 * r1 * h),
            ];
            for (name, pieces, truth) in paths {
                let what = format!("{name}, e = {e:e}, y {y0}..{y1}");
                let m = swept_square(&pieces, rho, e, (y0, y1))
                    .unwrap_or_else(|err| panic!("{what}: {err:?}"));
                let b = m.body;
                assert_full(&b, &what);
                let bad = violations(&b.edit(), Tolerance::default());
                assert!(bad.is_empty(), "{what}: {bad:?}");
                assert!(b.removed().is_empty(), "{what}: {:?}", b.removed());
                let mass = measure_to(&b, 1e-13).unwrap();
                let off = (mass.volume - truth).abs();
                assert!(
                    off <= mass.error.volume,
                    "{what}: volume {} vs {truth} (off {off:e})",
                    mass.volume
                );
            }
        }
    }
}

/// PF3850: the square reaching `e` past the axis of a bend between two stretches turning near
/// a half turn (2.7 to 3.1 rad), radius 1000 (the pin's band 1.41e-4), `e` from 2e-5 to
/// 1.3e-4: within the pin's band. Past about 2.64 rad the walls' meeting runs further per
/// unit reach (`e tan(theta / 2)`) than `turns`' spread test lets a vertex turn in place
/// (`4 e sin(theta / 2) + zone`), so the band past the axis is the reach where that test stops
/// passing, never under the zone, and beyond it the bend sweeps by sides, as SolidCraft's
/// `swept_run` sweeps every bend its profile reaches past. Full and testkit clean, within the
/// records' bound of the truth (a fin under the resolution gone where its far side is thin),
/// each one the pin builds within 2.3e-10 of the same volume. Before, the vertex turned in
/// place and `turns` refused it (`TightArc`).
#[test]
fn a_bend_near_a_half_turn_past_the_spread_test_sweeps_by_sides() {
    let cases: &[(f64, &[f64])] = &[
        (2.7, &[3e-5, 5e-5, 7e-5, 1e-4, 1.3e-4]),
        (2.9, &[3e-5, 5e-5, 7e-5, 1e-4, 1.3e-4]),
        (3.1, &[5e-5, 1e-4]),
    ];
    for &(theta, es) in cases {
        for &e in es {
            let what = format!("theta {theta}, e = {e:e}");
            let (made, truth) = walled_square(e, 1000.0, theta);
            let m = made.unwrap_or_else(|err| panic!("{what}: {err:?}"));
            let b = m.body;
            assert_full(&b, &what);
            let bad = violations(&b.edit(), Tolerance::default());
            assert!(bad.is_empty(), "{what}: {bad:?}");
            // every record warned of its kind (the union's closed fin is warned on each face
            // it leaves, three for its one record, as main warns it at radius 2: PF4278)
            let mut said: Vec<_> = m
                .faces
                .warnings
                .iter()
                .filter_map(|w| match w.kind {
                    WarningKind::FeatureRemoved { how } => Some(how),
                    _ => None,
                })
                .collect();
            let mut kept: Vec<_> = b.removed().iter().map(|r| r.how).collect();
            for v in [&mut said, &mut kept] {
                v.sort_unstable();
                v.dedup();
            }
            assert_eq!(said, kept, "{what}: {:?}", m.faces.warnings);
            let bound: f64 = b.removed().iter().map(|r| r.bound).sum();
            let mass = measure_to(&b, 1e-13).unwrap();
            let off = (mass.volume - truth).abs();
            // the radius-1000 placement's rounding (2.3e-10 here, the pin's alike)
            assert!(
                off <= bound + mass.error.volume + 1e-12 * truth,
                "{what}: volume {} vs {truth} (off {off:e}, bound {bound:e})",
                mass.volume
            );
        }
    }
}

/// PF4275, PF4273: the square reaching `e` past or short of the axis of a bend near a half
/// turn (2.9 and 3.1 rad) between two stretches, `|e|` under the zone, radius 2 and 1000.
/// There the walls' meeting runs further than `turns`' spread test lets a vertex turn in
/// place (`|e| tan(theta / 2) > 4 |e| sin(theta / 2) + zone` once `|e|` passes
/// `zone / (tan(theta / 2) - 4 sin(theta / 2))`, 2.3e-6 at 2.9 rad and 2.3e-7 at 3.1), so
/// the band no longer stops at the zone there: past the axis the bend sweeps by sides, as
/// SolidCraft's `swept_run` sweeps every bend its profile reaches past (`bends_reached`), and
/// short of it on its true arc where that arc's chord `2 |e| sin(theta / 2)` is the zone or
/// more. Full and testkit clean, within the records' bound of the truth (the radius-1000
/// placement's rounding, 2.2e-10, the pin's alike). The pin builds 3.1 rad `e` 1e-6 and 9e-6
/// at radius 2 and 1e-6 at radius 1000 at these volumes, 2.9 rad `e` 5e-6 at radius 2, and
/// fails the others here (SMLib's sweep or its check). Before, `turns` refused them all
/// (`TightArc`).
#[test]
fn a_bend_near_a_half_turn_within_the_zone_sweeps_by_sides_or_on_its_arc() {
    let cases: &[(f64, &[f64])] = &[
        (2.9, &[3e-6, 5e-6, 7e-6, 9e-6, -7e-6, -9e-6]),
        (3.1, &[1e-6, 3e-6, 9e-6, -7e-6, -9e-6]),
    ];
    for rho in [2.0, 1000.0] {
        for &(theta, es) in cases {
            for &e in es {
                let what = format!("radius {rho}, theta {theta}, e = {e:e}");
                let (made, truth) = walled_square(e, rho, theta);
                let m = made.unwrap_or_else(|err| panic!("{what}: {err:?}"));
                let b = m.body;
                assert_full(&b, &what);
                let bad = violations(&b.edit(), Tolerance::default());
                assert!(bad.is_empty(), "{what}: {bad:?}");
                // every record warned of its kind
                let mut said: Vec<_> = m
                    .faces
                    .warnings
                    .iter()
                    .filter_map(|w| match w.kind {
                        WarningKind::FeatureRemoved { how } => Some(how),
                        _ => None,
                    })
                    .collect();
                let mut kept: Vec<_> = b.removed().iter().map(|r| r.how).collect();
                for v in [&mut said, &mut kept] {
                    v.sort_unstable();
                    v.dedup();
                }
                assert_eq!(said, kept, "{what}: {:?}", m.faces.warnings);
                let bound: f64 = b.removed().iter().map(|r| r.bound).sum();
                let mass = measure_to(&b, 1e-13).unwrap();
                let off = (mass.volume - truth).abs();
                // the radius-1000 placement's rounding (2.2e-10 here, the pin's alike)
                assert!(
                    off <= bound + mass.error.volume + 1e-12 * truth,
                    "{what}: volume {} vs {truth} (off {off:e}, bound {bound:e})",
                    mass.volume
                );
            }
        }
    }
}

/// stretch-band-review-1: the square reaching `e` past the axis of a bend between two
/// stretches, `e` just over the zone and within the pin's band, turning 0.3 to 2.7 rad at
/// radius 1000 (and 2.2 to 2.7 at radius 2): the stretches are mitred past the axis (row
/// `PF5371`), at the section's true corner, Full and testkit clean, the truth, nothing left out.
/// Swept by sides they had testkit gaps (`UvGap`, `VertexOffEdge`) or the corner join refused
/// (`ChainCutTwice`, `SpreadPastCoincidence`, `UndecidedSpan`); then the vertex was turned in
/// place, the same body with the far side recorded as left out.
#[test]
fn a_bend_between_stretches_is_mitred_within_the_pins_band() {
    let cases: &[(f64, f64, f64)] = &[
        (1000.0, 0.3, 1e-4),
        (1000.0, 0.3, 1.3e-4),
        (1000.0, 0.5, 5e-5),
        (1000.0, 0.7, 3e-5),
        (1000.0, 1.0, 2e-5),
        (1000.0, 2.2, 1.2e-5),
        (1000.0, 2.5, 1.2e-5),
        (1000.0, 2.7, 1.2e-5),
        (2.0, 2.2, 1.2e-5),
        (2.0, 2.35, 1.2e-5),
        (2.0, 2.5, 1.2e-5),
        (2.0, 2.7, 1.2e-5),
    ];
    for &(rho, theta, e) in cases {
        let what = format!("radius {rho}, turn {theta}, e = {e:e}");
        let (made, truth) = walled_square(e, rho, theta);
        let m = made.unwrap_or_else(|err| panic!("{what}: {err:?}"));
        assert_exact(&m.body, &m.faces, truth, &what);
    }
}

/// A lone arc of `theta` about `+y` through `(2, 0, 0)` sweeping `loops`, which lie wholly
/// short of its axis (the line `x = 2` in the section): Full and testkit clean, nothing
/// undecided, no record or warning, the volume Pappus's `theta x area x (2 - centroid x)`.
fn assert_short_of_a_lone_bend(loops: &[Vec<Seg>], theta: f64, area: f64, cx: f64, what: &str) {
    assert_short_of_a_bend(loops, &lone_arc(2.0, theta), (0.0, theta), area, cx, what);
}

/// As [`assert_short_of_a_lone_bend`] on `pieces`, whose arcs turn `theta` about axes `2`
/// from the profile's origin and whose lines run `straight` in all: the volume `area x
/// straight + theta x area x (2 - centroid x)`.
fn assert_short_of_a_bend(
    loops: &[Vec<Seg>],
    pieces: &[Piece],
    (straight, theta): (f64, f64),
    area: f64,
    cx: f64,
    what: &str,
) {
    let made = sweep(
        &region(loops),
        &plain(),
        &path(pieces),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    );
    let m = made.unwrap_or_else(|err| panic!("{what}: {err:?}"));
    assert_full(&m.body, what);
    let bad = violations(&m.body.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{what}: {bad:?}");
    assert!(
        m.body.removed().is_empty(),
        "{what}: {:?}",
        m.body.removed()
    );
    assert!(
        m.faces.warnings.is_empty(),
        "{what}: {:?}",
        m.faces.warnings
    );
    let mass = measure_to(&m.body, 1e-13).unwrap();
    let truth = area * straight + theta * area * (2.0 - cx);
    let off = (mass.volume - truth).abs();
    assert!(
        off <= mass.error.volume + 1e-13 * truth,
        "{what}: volume {} vs {truth} (off {off:e}, measured to {:e})",
        mass.volume,
        mass.error.volume
    );
}

/// PF3373: a triangle's or kite's apex short of a lone bend's axis by the zone up to past
/// it, `e` from the zone to 1.5 zones (outside the lone bend's open band, so it sweeps
/// exactly). The apex's two lines sweep cones whose apexes stand `1.12 e` (triangle) or
/// `1.41 e` (kite) from the apex's rail, within the check's least pole reach (two zones):
/// written as cones, each rail's pcurve ran along the pole's line and the finish refused
/// `Defect(Finish(DogLeg))`. Now those walls are the revolutions of their lines: exact,
/// Full and testkit clean. The pin builds every one of these but the triangle at the zone
/// exactly (`SMLib's result is not a closed solid`).
#[test]
fn a_cone_wall_whose_apex_is_within_the_pole_reach_of_its_rail_builds_exactly() {
    let zone = doc().resolution().zone().mm();
    for theta in [FRAC_PI_2, 3.0 * FRAC_PI_2] {
        for k in [1.0, 1.001, 1.01, 1.1, 1.2, 1.4, 1.5] {
            let a = 2.0 - k * zone;
            let tri = polygon(&[[a - 6.0, -3.0], [a, 0.0], [a - 6.0, 3.0]]);
            let what = format!("triangle, turn {theta}, {k} zones short");
            assert_short_of_a_lone_bend(&[tri], theta, 18.0, a - 4.0, &what);
            let kite = polygon(&[[a - 6.0, 0.0], [a - 3.0, -3.0], [a, 0.0], [a - 3.0, 3.0]]);
            let what = format!("kite, turn {theta}, {k} zones short");
            assert_short_of_a_lone_bend(&[kite], theta, 18.0, a - 3.0, &what);
        }
    }
}

/// PF3373: a circle exactly the zone short of a lone bend's axis, its band's open edge: no
/// vertex turns there, so its wall is the exact ring torus. Before, the wall read its
/// circle's distance from the axis within the zone to rounding and took the horn torus,
/// which stands a zone off the circle, and the pcurve writer refused
/// `Defect(Pcurve(NeedsFit))` (the pin builds it, 133.24010354690438 at a quarter turn).
#[test]
fn a_circle_the_zone_short_of_a_lone_bends_axis_sweeps_its_ring_torus() {
    let zone = doc().resolution().zone().mm();
    for theta in [FRAC_PI_2, 3.0 * FRAC_PI_4, 3.0 * FRAC_PI_2] {
        for k in [1.0, 1.001, 1.01] {
            let c = 2.0 - k * zone - 3.0;
            let what = format!("circle, turn {theta}, {k} zones short");
            assert_short_of_a_lone_bend(
                &[vec![circle([c, 0.0], 3.0, true)]],
                theta,
                9.0 * PI,
                c,
                &what,
            );
        }
    }
}

/// PF3540: a circle of radius 1 short of a lone bend's axis (radius 2) by `e`, from the zone
/// to 1e-3, turned near a whole turn (`TAU - 0.01`, `TAU - 1e-4`) and a half turn. The
/// circle's seam was where it is given, nearest the axis, and the turn put its two caps'
/// vertices there `2 e |sin(theta / 2)|` apart (1.4e-7 at `TAU - 0.01`, `e` 1.4e-5): Full
/// found them within coincidence (`VerticesWithinCoincidence`), one point the body held
/// twice. The sweep now seams a lone bend's circles farthest from the axis
/// (`walls::seam_away`): Full and testkit clean, no record or warning, the volume Pappus's
/// `theta pi (1 + e)` (the pin builds these too, valid by its check). Four frames. Also a
/// ring (a hole of radius 0.99 about the same centre, its nearest point 0.01 + e from the
/// axis) at `TAU - 1e-4`, whose hole's vertices stood 1.1e-6 apart.
#[test]
fn a_circle_short_of_a_lone_bends_axis_near_a_whole_turn_is_full_clean() {
    let check = |m: &scx_make::Made<SweepFaces>, truth: f64, what: &str| {
        assert_full(&m.body, what);
        let bad = violations(&m.body.edit(), Tolerance::default());
        assert!(bad.is_empty(), "{what}: {bad:?}");
        assert!(m.body.removed().is_empty(), "{what}");
        assert!(m.faces.warnings.is_empty(), "{what}");
        let mass = measure_to(&m.body, 1e-13).unwrap();
        let off = (mass.volume - truth).abs();
        assert!(
            off <= mass.error.volume + 1e-12 * truth,
            "{what}: volume {} vs {truth} (off {off:e})",
            mass.volume
        );
    };
    for (k, frame) in four_frames().iter().enumerate() {
        for theta in [PI, TAU - 0.01, TAU - 1e-4] {
            for e in [1.01e-5, 1.4e-5, 1e-3] {
                let c = 2.0 - e - 1.0;
                let what = format!("frame {k}, turn {theta}, circle short by {e:e}");
                let m = lone_in(frame, &[vec![circle([c, 0.0], 1.0, true)]], 2.0, theta)
                    .unwrap_or_else(|x| panic!("{what}: {x:?}"));
                check(&m, theta * PI * (2.0 - c), &what);
            }
        }
        let (theta, c) = (TAU - 1e-4, 2.0 - 1e-3 - 1.0);
        let ring = [
            vec![circle([c, 0.0], 1.0, true)],
            vec![circle([c, 0.0], 0.99, false)],
        ];
        let what = format!("frame {k}, ring");
        let m = lone_in(frame, &ring, 2.0, theta).unwrap_or_else(|x| panic!("{what}: {x:?}"));
        check(&m, theta * PI * (1.0 - 0.99 * 0.99) * (2.0 - c), &what);
    }
}

/// PF3373: the triangle 1.5 zones short of the axis of a quarter bend between two lines,
/// and of one ending the path. Its apex's line sweeps, on the bend, a cone whose apex is
/// within the check's least pole reach of its rim, written as the revolution of the line;
/// that rim is the line edge the line pieces' walls share, which runs from the segment's
/// end to its start, so the revolution's pcurve on it runs `v = t - 1`. Written `v = -t`
/// it ran end for end and the finish refused `Defect(Finish(UseEndOffVertex))`; as a cone
/// (main before) it refused `DogLeg`.
#[test]
fn a_revolved_cone_wall_on_a_bend_between_lines_reads_its_reversed_rims() {
    let zone = doc().resolution().zone().mm();
    let a = 2.0 - 1.5 * zone;
    let tri = polygon(&[[a - 6.0, -3.0], [a, 0.0], [a - 6.0, 3.0]]);
    let cases: [(&str, Vec<Piece>, f64); 2] = [
        ("line, bend, line", bent(5.0, 2.0, 5.0), 10.0),
        ("line, bend", bent(5.0, 2.0, 0.0), 5.0),
    ];
    for (what, pieces, straight) in cases {
        let what = format!("triangle 1.5 zones short, {what}");
        assert_short_of_a_bend(
            std::slice::from_ref(&tri),
            &pieces,
            (straight, FRAC_PI_2),
            18.0,
            a - 4.0,
            &what,
        );
    }
}

/// PF3374, the ends' union (module `ends`): two half turns about `+y`, radius 3 about
/// `(3, 0, 0)` then radius `1 + e` about `(5 - e, 0, 0)`, come back onto the start's plane
/// heading the way they set out, `4 - 2e` to one side: the 6 x 6 square (`x` from -5 to 1)
/// shares area with itself there, so the path is swept in two halves and united, the second
/// half the union's tool (operand 1). The square clears the first half turn's axis (2 to 8
/// from it) and reaches `-e` past the second's, under the zone. That half turns its
/// vertices in place on the axis (a lone bend), recorded and warned on them, on its own
/// body. The union carries each warning onto the united body's vertex there, once per record
/// (main kept the tool's vertex ids, which name other vertices of the union).
/// The truth: the first half turn's annulus `3 pi (8^2 - 2^2)` and the second's near side
/// `3 pi (r1^2 - r0^2)` (`r1 = 6 + e`, `r0 = max(e, 0)`; a side past the axis sweeps inside
/// it), on either side of the plane; the turned vertices drop or fill a wedge within the
/// records' bound.
#[test]
fn a_path_back_onto_its_plane_warns_what_its_halves_removed() {
    let zone = doc().resolution().zone().mm();
    for e in [-1e-7, -1e-6, -5e-6, -9e-6] {
        let what = format!("two half turns back onto the plane, e = {e:e}");
        let made = back_onto_the_plane(e).unwrap_or_else(|x| panic!("{what}: {x:?}"));
        let b = &made.body;
        assert_eq!(b.removed().len(), 2, "{what}");
        let (r1, r0) = (6.0 + e, e.max(0.0));
        let truth = 3.0 * PI * (64.0 - 4.0) + 3.0 * PI * (r1 * r1 - r0 * r0);
        // Full clean and within the records' bound of the truth
        assert_full(b, &what);
        assert_warned_per_record(b, &made.faces.warnings, &what);
        // each on a vertex the half turn turned, on its axis (`x = 5 - e`, `z = 0`)
        for w in &made.faces.warnings {
            let scx_brep::Entity::Vertex(v) = w.entity else {
                panic!("{what}: {w:?}");
            };
            let p = b.vertex(v).unwrap().point();
            assert!(
                fmath::hypot(p.x - (5.0 - e), p.z) <= zone,
                "{what}: {w:?} at {p:?}"
            );
        }
        let bound: f64 = b.removed().iter().map(|r| r.bound).sum();
        let mass = measure_to(b, 1e-13).unwrap();
        let off = (mass.volume - truth).abs();
        assert!(
            off <= bound + mass.error.volume,
            "{what}: volume {} vs truth {truth} (off {off:e}, bound {bound:e})",
            mass.volume
        );
    }
}

/// The sweep of [`a_path_back_onto_its_plane_warns_what_its_halves_removed`].
fn back_onto_the_plane(e: f64) -> Result<scx_make::Made<SweepFaces>, MakeError> {
    let sq = polygon(&[[-5.0, -3.0], [1.0, -3.0], [1.0, 3.0], [-5.0, 3.0]]);
    let y = unit(0.0, 1.0, 0.0);
    let pieces = [
        Piece::Arc {
            centre: p3(3.0, 0.0, 0.0),
            axis: y,
            start: Point3::ORIGIN,
            angle: PI,
        },
        Piece::Arc {
            centre: p3(5.0 - e, 0.0, 0.0),
            axis: y,
            start: p3(6.0, 0.0, 0.0),
            angle: PI,
        },
    ];
    sweep(
        &region(&[sq]),
        &plain(),
        &path(&pieces),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
}

/// PF3372: the 6 x 6 square short of a lone half or three-quarter bend's axis (radius 2) by
/// the zone and a little more sweeps as it lies, exactly: `theta x 3 (r1^2 - r0^2)`, `r0 =
/// -e`, `r1 = 6 - e`, Full clean with nothing undecided, no record and no warning (bend-band-2
/// left one Full undecided at -1e-5 .. -1.4e-5; clean on main since).
#[test]
fn a_square_short_of_a_lone_half_or_three_quarter_bends_axis_by_the_zone_is_decided() {
    for theta in [PI, 1.5 * PI] {
        for e in [-1e-5, -1.01e-5, -1.2e-5, -1.4e-5, -2e-5] {
            let what = format!("theta {theta}, e = {e:e}");
            let a = 2.0 + e;
            let sq = polygon(&[[a - 6.0, -3.0], [a, -3.0], [a, 3.0], [a - 6.0, 3.0]]);
            let made = sweep(
                &region(&[sq]),
                &plain(),
                &path(&lone_arc(2.0, theta)),
                &PLAIN,
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap_or_else(|x| panic!("{what}: {x:?}"));
            let b = &made.body;
            let found = scx_check::check(b, &mut PlainCx::new().cx(&doc()), scx_check::Scope::Full)
                .unwrap();
            assert!(found.list.is_empty(), "{what}: {found:?}");
            assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
            assert!(b.removed().is_empty(), "{what}: {:?}", b.removed());
            assert!(
                made.faces.warnings.is_empty(),
                "{what}: {:?}",
                made.faces.warnings
            );
            let (r0, r1) = (-e, 6.0 - e);
            let truth = theta * 3.0 * (r1 * r1 - r0 * r0);
            let mass = measure_to(b, 1e-13).unwrap();
            let off = (mass.volume - truth).abs();
            assert!(
                off <= mass.error.volume,
                "{what}: volume {} vs {truth} (off {off:e}, measured to {:e})",
                mass.volume,
                mass.error.volume
            );
        }
    }
}

/// PF3440: the D ([`d_with_legs`] on no legs: a semicircle of radius 2 closed by its
/// diameter) under the bar `[-w, w]` 1 high, mitred at both corners (PF3469), for bars short
/// of `2 - sqrt 2` (where the mitre line first meets the circle of radius `2 - w` before the
/// diameter band's inner edge does not). In the plane the swept set is the D grown by `w`
/// with mitred corners, `(4 + 2 w) w + pi (2 + w)^2 / 2`, less its hole, the disc of radius
/// `r = 2 - w` past the line `w` in from the diameter. The mitre then takes from it, at each
/// corner, the sliver between that line, the mitre line and the circle: on the line's side of
/// the mitre and past its band, it is no run's. Main's "loss" of 0.012 against the swept set
/// at `w = 0.5` is these two slivers, and the pin builds the same (10.242805). The slivers are
/// material: they lie inside the corner, short of the parabola where the two runs are equally far
/// from both sides (`right`, the swept set here). So the sweep keeps them (PF11426).
#[test]
fn a_bar_round_the_d_keeps_the_slivers_its_mitres_would_lose() {
    let d = d_with_legs(0.0, &[]);
    for (w, right) in [(0.25_f64, 5.138_607), (0.4, 8.213_087), (0.5, 10.254_925)] {
        let r = 2.0 - w;
        let grown = (4.0 + 2.0 * w) * w + PI * (2.0 + w) * (2.0 + w) / 2.0;
        let hole = r * r * fmath::acos(w / r) - w * (r * r - w * w).sqrt();
        // the sliver: over `w <= y <= top`, from the mitre line `x = y` to the circle
        // `x = 2 - sqrt(r^2 - y^2)`, `top` where they meet ([`under_circle`])
        let top = 1.0 - ((r * r - 2.0) / 2.0).sqrt();
        let sliver = 2.0 * (top - w)
            - (top * top - w * w) / 2.0
            - (under_circle(r, top) - under_circle(r, w));
        let want = grown - hole - 2.0 * sliver;
        if w == 0.5 {
            assert!(
                (want - 10.242_805).abs() < 1e-6,
                "the pin's 10.242805 vs {want}"
            );
        }
        for (pieces, way) in [(d.clone(), "forward"), (reversed(&d), "reversed")] {
            let what = format!("w {w}, {way}");
            let made = sweep(
                &region(&[across(w, 1.0)]),
                &at_start(&pieces),
                &path(&pieces),
                &PLAIN,
                &mut PlainCx::new().cx(&doc()),
            );
            assert!(
                (right - (grown - hole)).abs() < 1e-6,
                "{what}: the swept set"
            );
            let m = whole_at_the_corner(made, want, right, &what);
            assert_eq!(m.body.shells().len(), 2, "{what}");
        }
    }
}

/// An arc of radius `rho` about the `y` axis through `(rho, 0, 0)`, from `from` round by
/// `angle` (the path's start at `from = 0` the origin), its centre moved by `dc` and its axis
/// tilted by `tilt` (in `x` and `z`).
fn coaxial_arc(rho: f64, from: f64, angle: f64, dc: [f64; 3], tilt: [f64; 2]) -> Piece {
    Piece::Arc {
        centre: p3(rho + dc[0], dc[1], dc[2]),
        axis: unit(tilt[0], 1.0, tilt[1]),
        start: p3(rho - rho * fmath::cos(from), 0.0, rho * fmath::sin(from)),
        angle,
    }
}

/// PF3388: a lone bend split in two arcs whose second's centre or axis is off the first's by
/// rounding is still one axis: `walls::lone_axis` (and the runs `bent` joins) compare them
/// within the coincidence reach at the profile's lever, not bit for bit. A square past the
/// axis by 1.25e-5 and 1e-3 swept round two eighth turns of radius 2, the second arc's centre
/// moved along or off the axis or its axis tilted by 1e-15 to 1e-9: built as the exact path
/// (main refused from 1e-15, `Pcurve(OffSurface)`, or swept the two arcs as two bends with
/// records), Full clean, nothing removed, Pappus' volume over the square's two parts. (Past by
/// 1.2e-5 before PF3489: the quarter fin's largest ball, `9.94e-6`, is under the zone, so it
/// is gone there, as `a_fin_past_a_lone_quarter_bends_axis_under_the_zone_by_its_ball_is_gone`
/// checks; 1.25e-5 stands, ball `1.036e-5`.)
#[test]
fn a_lone_bend_in_two_arcs_off_one_axis_by_rounding_is_one_bend() {
    let rho = 2.0;
    for e in [1.25e-5, 1e-3] {
        let a = rho + e;
        let sq = polygon(&[[a - 6.0, -3.0], [a, -3.0], [a, 3.0], [a - 6.0, 3.0]]);
        // a quarter turn of the square's part on the path's side of the axis (out to `6 - e`)
        // and of its part past it (out to `e`), each swept whole
        let want = FRAC_PI_2 * 3.0 * ((6.0 - e) * (6.0 - e) + e * e);
        for d in [0.0, 1e-15, 1e-12, 1e-9] {
            let moved: [([f64; 3], [f64; 2]); 5] = [
                ([d, 0.0, 0.0], [0.0; 2]),
                ([0.0, d, 0.0], [0.0; 2]),
                ([0.0, 0.0, d], [0.0; 2]),
                ([0.0; 3], [d, 0.0]),
                ([0.0; 3], [0.0, d]),
            ];
            for (k, (dc, tilt)) in moved.into_iter().enumerate() {
                let what = format!("past by {e:e}, second arc moved {k} by {d:e}");
                let pieces = [
                    coaxial_arc(rho, 0.0, FRAC_PI_4, [0.0; 3], [0.0; 2]),
                    coaxial_arc(rho, FRAC_PI_4, FRAC_PI_4, dc, tilt),
                ];
                let made = sweep(
                    &region(std::slice::from_ref(&sq)),
                    &plain(),
                    &path(&pieces),
                    &PLAIN,
                    &mut PlainCx::new().cx(&doc()),
                )
                .unwrap_or_else(|x| panic!("{what}: {x:?}"));
                assert_full(&made.body, &what);
                assert!(made.body.removed().is_empty(), "{what}");
                assert!(made.faces.warnings.is_empty(), "{what}");
                let v = measure_to(&made.body, 1e-13).unwrap().volume;
                assert!((v - want).abs() <= 1e-12 * want, "{what}: {v} vs {want}");
            }
        }
    }
}

/// `p` turned by `angle` right-handed about the line through `centre` along `axis`.
fn turned_about(p: Point3, centre: Point3, axis: Vec3, angle: f64) -> Point3 {
    let k = axis.normalized().unwrap().as_vec();
    let v = p - centre;
    let (s, c) = fmath::sin_cos(angle);
    centre + (v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c)))
}

/// Where a section's place `p` at the start of the arcs `pieces` lies at their end: turned
/// by each arc about its own axis line, and at each joint by the turn taking the arc before's
/// end tangent to the next one's start tangent (the path's kink, about their common normal
/// through the joint).
fn along_arcs(p: Point3, pieces: &[Piece]) -> Point3 {
    let mut p = p;
    let mut before: Option<Vec3> = None;
    for piece in pieces {
        let Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } = *piece
        else {
            continue;
        };
        let k = axis.as_vec();
        let tangent = |at: Point3| k.cross(at - centre).normalized().unwrap().as_vec();
        if let Some(t) = before {
            let n = t.cross(tangent(start));
            if n.length() > 1e-15 {
                p = turned_about(p, start, n, fmath::atan2(n.length(), t.dot(tangent(start))));
            }
        }
        p = turned_about(p, centre, k, angle);
        before = Some(tangent(turned_about(start, centre, k, angle)));
    }
    p
}

/// PF3388 fix round (sweep-bend-review-1 FIX 1): two arcs are one run only while the places
/// the second sweeps stay within the coincidence reach of where the first's axis would turn
/// them, the drifts summed along the run (`walls::drift`, `walls::one_axis_run`). The first
/// test, the centre's distance plus the tilt times the lever unscaled, let a half turn about
/// a centre 0.99 zone off land the end cap 1.98 zone off the path (and 1.53 zone with the
/// axis tilted by as much at the lever; main refused that one). A square past the axis by
/// 1.2e-5 or short of it by half its width, swept a quarter turn and then a half turn whose
/// centre is moved along x or z, or whose axis is tilted in x or z, by 0.5 and 0.99 zone (at
/// the lever): built, the end cap's far corners lie where the path's own turns put them
/// ([`along_arcs`], each arc about its own axis, the kink at the joint between), within the
/// zone and the rounding at the pieces' size; or refused by name, as main.
#[test]
fn a_half_turn_off_the_first_arc_s_axis_by_most_of_the_zone_keeps_its_end_cap_on_the_path() {
    let zone = doc().resolution().zone().mm();
    let reach = scx_num::tol::zone_reach_3d(Length::from_mm(zone), 8.0).mm();
    let rho = 2.0;
    let (w, h) = (6.0, 3.0);
    let (t1, t2) = (FRAC_PI_2, PI);
    for e in [-0.5 * w, 1.2e-5] {
        let a = rho + e;
        let corners = [[a - w, -h], [a, -h], [a, h], [a - w, h]];
        let sq = polygon(&corners);
        let lever = rho + fmath::hypot(w, h);
        for kind in 0..4 {
            for m in [0.5, 0.99] {
                let d = m * zone;
                let (dc, tilt) = match kind {
                    0 => ([d, 0.0, 0.0], [0.0; 2]),
                    1 => ([0.0, 0.0, d], [0.0; 2]),
                    2 => ([0.0; 3], [d / lever, 0.0]),
                    _ => ([0.0; 3], [0.0, d / lever]),
                };
                let what = format!("past by {e:e}, second arc moved {kind} by {m} zone");
                let pieces = [
                    coaxial_arc(rho, 0.0, t1, [0.0; 3], [0.0; 2]),
                    coaxial_arc(rho, t1, t2, dc, tilt),
                ];
                let made = match sweep(
                    &region(std::slice::from_ref(&sq)),
                    &plain(),
                    &path(&pieces),
                    &PLAIN,
                    &mut PlainCx::new().cx(&doc()),
                ) {
                    Ok(made) => made,
                    Err(x) => {
                        assert!(
                            matches!(x, MakeError::Unsupported(_) | MakeError::Refused(_)),
                            "{what}: {x:?}"
                        );
                        continue;
                    }
                };
                // the far corners from the axis: the near ones (past it, or within the drift of
                // the second arc's axis) turned a half turn lie inside the swept solid
                let worst = corners
                    .iter()
                    .filter(|c| c[0] < a - 1.0)
                    .map(|c| {
                        let p = along_arcs(p3(c[0], c[1], 0.0), &pieces);
                        made.body
                            .vertices()
                            .map(|v| (v.point() - p).length())
                            .fold(f64::INFINITY, f64::min)
                    })
                    .fold(0.0, f64::max);
                assert!(
                    worst <= reach,
                    "{what}: an end corner {worst:e} off the path"
                );
            }
        }
    }
}

/// PF3440: the bar `[-w, w]` 1 high holed `[-w / 2, w / 5] x [0.3, 0.7]` round
/// [`one_round_corner`] (three square corners and one rounded 2), from every start and both
/// ways round: a ring with a hollow, 4 shells (the outer surface and the hollow's, each seen
/// from both sides). Each offset band `[a, b]` of the path, length `L = 116 + pi`, mitred at
/// its square corners, is `(b - a) L + K (b^2 - a^2) / 2`, `K = 6 + pi / 2` (three corners'
/// `2 tan 45` and the round one's quarter turn), `a`, `b` outward: the bar's band less 0.4 of
/// the hole's. The pin builds the same (306.669869 one way round, 308.100749 the other).
#[test]
fn a_holed_bar_round_a_closed_path_with_a_rounded_corner_is_a_hollow_ring() {
    let w = 1.5;
    let (length, k) = (116.0 + PI, 6.0 + PI / 2.0);
    let band = |a: f64, b: f64| (b - a) * length + k * (b * b - a * a) / 2.0;
    let hole: Vec<Seg> = polygon(&[
        [-0.5 * w, 0.3],
        [-0.5 * w, 0.7],
        [0.2 * w, 0.7],
        [0.2 * w, 0.3],
    ]);
    for (round, way, out) in [
        (one_round_corner(), "forward", -1.0),
        (reversed(&one_round_corner()), "reversed", 1.0),
    ] {
        let (a, b) = (out * -0.5 * w, out * 0.2 * w);
        let want = band(-w, w) - 0.4 * band(a.min(b), a.max(b));
        for s in 0..round.len() {
            let mut pieces = round.clone();
            pieces.rotate_left(s);
            let what = format!("{way}, from piece {s}");
            let m = sweep(
                &region(&[across(w, 1.0), hole.clone()]),
                &at_start(&pieces),
                &path(&pieces),
                &PLAIN,
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap();
            assert_volume(&m.body, want, &what);
            assert_full(&m.body, &what);
            assert_eq!(m.body.shells().len(), 4, "{what}");
        }
    }
}

/// PF3440: a sector of 300 degrees (radius 5 from the origin along `+x`, the arc about `y`,
/// the other radius back) under the bar `[-2, 2]` 1 high. The two arc-end corners' mitre
/// lines pass 5 / sqrt 2 = 3.54 from the axis, missing the circle of radius 3 the bar's
/// inner edge sweeps, on an arc of more than a half turn: the mitre leaves the arc run's cut
/// undefined, and both corners are built as their runs' union, each named by a
/// `CornerNotMitred` warning (PF3722), as the 240 degree sector's are. Before, the arc's two
/// leads, side by side in the 60 degree gap, sent the run to main's boxes and dropped the
/// warning: 140.793874, the pin's box answer. The swept set's area 143.158532 (the polygon
/// union of the bands and the corners' outer wedges, two harnesses to 1e-6), 1 high. Since PF11426
/// both corners are cut where their runs meet, the same set, with no warning.
#[test]
fn a_bar_round_a_300_degree_sector_whose_mitres_miss_its_inner_circle_is_united() {
    let (radius, phi) = (5.0_f64, f64::to_radians(300.0));
    let start = p3(radius, 0.0, 0.0);
    let end = p3(radius * fmath::cos(phi), 0.0, -radius * fmath::sin(phi));
    let sector = vec![
        line(Point3::ORIGIN, start),
        Piece::Arc {
            centre: Point3::ORIGIN,
            axis: unit(0.0, 1.0, 0.0),
            start,
            angle: phi,
        },
        line(end, Point3::ORIGIN),
    ];
    let want = 143.158_532;
    for (round, way) in [(sector.clone(), "forward"), (reversed(&sector), "reversed")] {
        for s in 0..round.len() {
            let mut pieces = round.clone();
            pieces.rotate_left(s);
            let what = format!("{way}, from piece {s}");
            let m = sweep(
                &region(&[across(2.0, 1.0)]),
                &at_start(&pieces),
                &path(&pieces),
                &PLAIN,
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap();
            let got = measure_to(&m.body, 1e-9).unwrap().volume;
            assert!((got - want).abs() <= 2e-6, "{what}: volume {got} vs {want}");
            assert_full(&m.body, &what);
            assert_eq!(m.body.shells().len(), 2, "{what}");
            let unmitred = m
                .faces
                .warnings
                .iter()
                .filter(|x| matches!(x.kind, WarningKind::CornerNotMitred { .. }))
                .count();
            // the arc's corners are cut where its runs meet (PF11426)
            assert_eq!(unmitred, 0, "{what}");
        }
    }
}

/// PF3400: a circle swept round a lone bend, crossing its axis by `e` on a grid both sides
/// of the zone (1e-5), plain and far frames, R2 r1 and R100 r5, turns short of and past a
/// half turn. Under the zone the lens past the axis is gone, recorded and warned, and the
/// rest swept exact: the volume within the records' bound of the truth with the lens kept
/// (`past_axis_truth`; main's horn torus was off it by `angle pi r^2 e / 2`), Full clean.
/// Where the lens is too short across to cut (its chord along the axis under the zone: R2
/// r1 at 1e-11) the walls' horn torus stays, its slivers recorded with a bound that covers
/// the move. At the zone or more the circle is swept by sides, its fin past the axis gone
/// where thinner than the resolution (recorded), else standing: Full clean with the truth
/// in the bound, or refused by name where the sides' corner joins are not built
/// (`CornerJoin`, `BendCut`); never a defect.
#[test]
fn a_circle_past_a_lone_bend_s_axis_either_side_of_the_zone() {
    let far = Frame::new(
        p3(137.0, 251.0, -93.0),
        Vec3::new(-0.3, 0.7, 0.2),
        Vec3::new(1.0, 1.0, 0.0),
    )
    .unwrap();
    let below = [
        (2.4, 1e-9),
        (2.4, 5e-6),
        (2.4, 9.99e-6),
        (1.5 * PI, 1e-9),
        (1.5 * PI, 5e-6),
        (1.5 * PI, 9.99e-6),
        (0.3, 1e-11),
        (2.4, 1e-11),
    ];
    for (k, frame) in [plain(), far].iter().enumerate() {
        for [big, r] in [[2.0, 1.0], [100.0, 5.0]] {
            for (angle, e) in below {
                assert_past_the_axis(frame, k, [big, r], e, angle);
            }
            for angle in [0.3, FRAC_PI_2, PI, 1.5 * PI] {
                for e in [1e-5, 1.2e-5, 2e-5] {
                    let what = format!("frame {k}, bend {angle} R{big} r{r} past by {e:e}");
                    match touching_made_in(frame, [big, r], e, angle) {
                        Ok(made) => {
                            if k == 0 {
                                assert_full(&made.body, &what);
                            } else {
                                assert_full_but_radial_exhausted(&made.body, &what);
                            }
                            let bound: f64 = made.body.removed().iter().map(|r| r.bound).sum();
                            // PF3544: the sides past the axis at a quarter turn and on are
                            // built now; on some the measure cannot reach 1e-13 (R100 r5
                            // past by 2e-5, `StepControl`): its error is added.
                            let mass = [1e-13, 1e-12, 1e-11, 1e-10, 1e-9]
                                .into_iter()
                                .find_map(|a| measure_to(&made.body, a).ok())
                                .unwrap_or_else(|| panic!("{what}: no measure"));
                            let v = mass.volume;
                            let bound = bound + mass.error.volume;
                            let want = past_axis_truth(r, e, angle);
                            assert!(
                                (v - want).abs() <= bound + 1e-12 * want.max(1.0),
                                "{what}: {v} vs {want}, bound {bound}"
                            );
                        }
                        Err(MakeError::Unsupported(
                            Unsupported::CornerJoin(_) | Unsupported::BendCut(_),
                        )) => {}
                        Err(x) => panic!("{what}: {x:?}"),
                    }
                }
            }
        }
    }
}

/// PF3400 with PF3541 (widened 12-13): half turns and turns a hair either side of one
/// (`pi -+ 1e-6`) in the far frame, past the axis by 1e-10 to 1e-7, four sizes: the lens cut
/// off and the rest swept exact, as `a_circle_past_a_lone_bend_s_axis_either_side_of_the_zone`
/// (main swept the horn torus `e / 2` off). The spindle wall's start and end meridians leave
/// its pole in one plane through the wall's normal about `2 sqrt(2 e / r)` apart, which the
/// Full check leaves undecided (`LoopsCross`, for precision or its budget spent): that one
/// entry is allowed, nothing else (PF3541: read along the normal they are clear in space,
/// but the frame across the face, its gap there zero to rounding, cannot bound crossings in
/// the face).
#[test]
fn a_half_turn_far_from_the_origin_past_the_axis_leaves_only_pf3541_open() {
    let far = Frame::new(
        p3(137.0, 251.0, -93.0),
        Vec3::new(-0.3, 0.7, 0.2),
        Vec3::new(1.0, 1.0, 0.0),
    )
    .unwrap();
    for [big, r] in [[2.0, 1.0], [100.0, 5.0], [20.0, 10.0], [3.0, 0.1]] {
        for angle in [PI - 1e-6, PI, PI + 1e-6] {
            for e in [1e-10, 1e-9, 1e-8, 1e-7] {
                // R3 r0.1 at 1e-10: the lens's chord along the axis is under the zone, the
                // walls' horn torus (main's route; its records and truth are not these)
                if r == 0.1 && e == 1e-10 {
                    continue;
                }
                assert_past_the_axis(&far, 1, [big, r], e, angle);
            }
        }
    }
}

/// PF3954: a sector of 295 and of 295.5 degrees (radius 5 from the origin along `+x`, the arc
/// about `-y`, the other radius back) under the bar `[-1.8, 4.5]` 1 high, its 4.5 on the
/// loop's outside, and the bar `[-4.5, 1.8]` round the reversed sector, the same swept set.
/// Both arc-end corners' mitres miss the circle of radius 3.2 the bar's inner edge sweeps: the
/// mitre leaves the arc run's cut undefined, and both corners are their runs' union, each named
/// by a `CornerNotMitred` warning (PF3722). The arc's two leads cross in the 65 degree gap:
/// swept with the arc they made one body overlapping itself, and the Boolean cutting it
/// failed (`Seeds`, a Defect); each lead is now swept alone and cut by its own cutter. The
/// swept set's area (the union of the bands, the annulus sector and the corners' mitred outer
/// wedges, by two harnesses: a polygon union and a polar integration over rays from the
/// origin, to 5e-6), 1 high. The pin refuses both (its mitre Boolean fails non-manifold). Since
/// PF11426 both corners are cut where their runs meet, the same set, with no warning.
#[test]
fn a_bar_round_a_295_degree_sector_whose_leads_cross_in_the_gap_is_united() {
    for (deg, want) in [(295.0_f64, 275.639_595), (295.5, 275.725_210)] {
        let (radius, phi) = (5.0_f64, f64::to_radians(deg));
        let start = p3(radius, 0.0, 0.0);
        let end = p3(radius * fmath::cos(phi), 0.0, radius * fmath::sin(phi));
        let sector = vec![
            line(Point3::ORIGIN, start),
            Piece::Arc {
                centre: Point3::ORIGIN,
                axis: unit(0.0, -1.0, 0.0),
                start,
                angle: phi,
            },
            line(end, Point3::ORIGIN),
        ];
        for (round, way, bar) in [
            (sector.clone(), "forward", [-1.8, 4.5]),
            (reversed(&sector), "reversed", [-4.5, 1.8]),
        ] {
            for s in 0..round.len() {
                let mut pieces = round.clone();
                pieces.rotate_left(s);
                let what = format!("{deg} degrees, {way}, from piece {s}");
                let m = sweep(
                    &region(&[polygon(&[
                        [bar[0], 0.0],
                        [bar[1], 0.0],
                        [bar[1], 1.0],
                        [bar[0], 1.0],
                    ])]),
                    &at_start(&pieces),
                    &path(&pieces),
                    &PLAIN,
                    &mut PlainCx::new().cx(&doc()),
                )
                .unwrap();
                let got = measure_to(&m.body, 1e-9).unwrap().volume;
                assert!((got - want).abs() <= 1e-5, "{what}: volume {got} vs {want}");
                assert_full(&m.body, &what);
                assert_eq!(m.body.shells().len(), 2, "{what}");
                let unmitred = m
                    .faces
                    .warnings
                    .iter()
                    .filter(|x| matches!(x.kind, WarningKind::CornerNotMitred { .. }))
                    .count();
                // the arc's corners are cut where its runs meet (PF11426)
                assert_eq!(unmitred, 0, "{what}");
            }
        }
    }
}

/// PF3982: the sectors of PF3954 opened to 296, 298, 302 and 303 degrees. Past 295 degrees each
/// radius's band, 4.5 wide on the gap side, reaches the other radius's arc corner (radius 5,
/// the gap under 65 degrees: 5 sin(gap) < 4.5), so the cutter at one arc corner takes the
/// other radius's sweep: the radii run took main's boxes and came out 35 to 44 short
/// (240.418 for 275.807 at 296) without a warning. The corners there are unmitred (PF3722),
/// so that lead is swept alone, cut by its own cutter (PF3954); the radii run then ends square
/// at both arc corners and its two lines' mitre at the apex reaches past their far ends
/// (4.5 / tan(gap / 2) > 5), the walls' `MitresMeet`, so the apex is cut too (PF3073's route)
/// and the runs are united. The swept set's area by the two harnesses of PF3954 (to 5e-6),
/// 1 high. Since PF11426 both corners are cut where their runs meet, which is the same set, and
/// neither is named by `CornerNotMitred` any more.
#[test]
fn a_bar_round_a_sector_past_295_degrees_whose_bands_reach_the_other_radius_is_united() {
    for (deg, want) in [
        (296.0_f64, 275.806_533),
        (298.0, 276.086_808),
        (302.0, 276.406_819),
        (303.0, 276.430_505),
    ] {
        let (radius, phi) = (5.0_f64, f64::to_radians(deg));
        let start = p3(radius, 0.0, 0.0);
        let end = p3(radius * fmath::cos(phi), 0.0, radius * fmath::sin(phi));
        let sector = vec![
            line(Point3::ORIGIN, start),
            Piece::Arc {
                centre: Point3::ORIGIN,
                axis: unit(0.0, -1.0, 0.0),
                start,
                angle: phi,
            },
            line(end, Point3::ORIGIN),
        ];
        for (round, way, bar) in [
            (sector.clone(), "forward", [-1.8, 4.5]),
            (reversed(&sector), "reversed", [-4.5, 1.8]),
        ] {
            for s in 0..round.len() {
                let mut pieces = round.clone();
                pieces.rotate_left(s);
                let what = format!("{deg} degrees, {way}, from piece {s}");
                let m = sweep(
                    &region(&[polygon(&[
                        [bar[0], 0.0],
                        [bar[1], 0.0],
                        [bar[1], 1.0],
                        [bar[0], 1.0],
                    ])]),
                    &at_start(&pieces),
                    &path(&pieces),
                    &PLAIN,
                    &mut PlainCx::new().cx(&doc()),
                )
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let got = measure_to(&m.body, 1e-9).unwrap().volume;
                assert!((got - want).abs() <= 1e-5, "{what}: volume {got} vs {want}");
                assert_full(&m.body, &what);
                assert_eq!(m.body.shells().len(), 2, "{what}");
                let unmitred = m
                    .faces
                    .warnings
                    .iter()
                    .filter(|x| matches!(x.kind, WarningKind::CornerNotMitred { .. }))
                    .count();
                // the arc's corners are cut where its runs meet (PF11426)
                assert_eq!(unmitred, 0, "{what}");
            }
        }
    }
}

/// PF11426: near a whole turn the outer corners at the arc's two ends cross the line halving the
/// gap, from atan(4.5 / 9.5) = 25.35 degrees for a bar 4.5 wide there. The mitre at the apex trims
/// the radii's tips (PF3469). The area of that body put together from plain shapes: the ring, the
/// radii's bands cut on the halving line and at 45 degrees, and the arc's own corners.
#[test]
fn a_bar_round_a_sector_near_a_whole_turn_is_trimmed_at_the_apex() {
    for (deg, inside, want) in [
        (310.0_f64, 1.8, 275.826_361_5),
        (330.0, 1.8, 275.071_654_2),
        (330.0, 0.5, 232.589_897_4),
        (350.0, 0.5, 231.331_239_9),
    ] {
        let (radius, phi) = (5.0_f64, deg.to_radians());
        let start = p3(radius, 0.0, 0.0);
        let end = p3(radius * fmath::cos(phi), 0.0, radius * fmath::sin(phi));
        let pieces = [
            line(Point3::ORIGIN, start),
            Piece::Arc {
                centre: Point3::ORIGIN,
                axis: unit(0.0, -1.0, 0.0),
                start,
                angle: phi,
            },
            line(end, Point3::ORIGIN),
        ];
        let what = format!("{deg} degrees, {inside} inside");
        let bar = [[-inside, 0.0], [4.5, 0.0], [4.5, 1.0], [-inside, 1.0]];
        let m = sweep(
            &region(&[polygon(&bar)]),
            &at_start(&pieces),
            &path(&pieces),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let got = measure_to(&m.body, 1e-9).unwrap().volume;
        assert!((got - want).abs() <= 1e-6, "{what}: {got} vs {want}");
        assert_full(&m.body, &what);
    }
}

/// `piece` split at the fraction `f` of its length: the part before and the part after.
fn split_at(piece: &Piece, f: f64) -> (Piece, Piece) {
    match *piece {
        Piece::Line { from, to } => {
            let mid = from + (to - from) * f;
            (line(from, mid), line(mid, to))
        }
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } => {
            let (v, a) = (start - centre, axis.as_vec());
            let (c, s) = (fmath::cos(angle * f), fmath::sin(angle * f));
            let mid = centre + (v * c + a.cross(v) * s + a * (a.dot(v) * (1.0 - c)));
            (
                Piece::Arc {
                    centre,
                    axis,
                    start,
                    angle: angle * f,
                },
                Piece::Arc {
                    centre,
                    axis,
                    start: mid,
                    angle: angle * (1.0 - f),
                },
            )
        }
        Piece::Helix { .. } => unreachable!("lines and arcs"),
    }
}

/// Closed path `round` started at the fraction `f` of its piece `k`: the part after, the
/// pieces after `k` round to it, and the part before.
fn started_inside(round: &[Piece], k: usize, f: f64) -> Vec<Piece> {
    let (before, after) = split_at(&round[k], f);
    let mut out = vec![after];
    out.extend(round[k + 1..].iter().copied());
    out.extend(round[..k].iter().copied());
    out.push(before);
    out
}

/// PF4039: the sectors of PF3982 (296, 298, 302 and 303 degrees, the bar `[-1.8, 4.5]` forward and
/// `[-4.5, 1.8]` reversed) started inside a piece. Started in the middle of the arc the sweep
/// came out 33 to 45 short with no warning (240.418 for 275.807 at 296), and at a third of it
/// refused `CornerWallLost`, where every start at a corner builds the swept set: the runs were
/// planned from the pieces as given. A closed path started inside a piece is now swept from
/// its first corner with that piece whole, so every start gives the same body: the swept set
/// to 1e-5, Full clean, 2 shells, and the two halves of the split piece naming the same walls.
/// The arc's corners are cut where its runs meet, with no `CornerNotMitred` (PF11426).
#[test]
fn a_bar_round_a_sector_past_295_degrees_builds_the_same_body_from_any_start() {
    for (deg, want) in [
        (296.0_f64, 275.806_533),
        (298.0, 276.086_808),
        (302.0, 276.406_819),
        (303.0, 276.430_505),
    ] {
        let (radius, phi) = (5.0_f64, f64::to_radians(deg));
        let start = p3(radius, 0.0, 0.0);
        let end = p3(radius * fmath::cos(phi), 0.0, radius * fmath::sin(phi));
        let sector = vec![
            line(Point3::ORIGIN, start),
            Piece::Arc {
                centre: Point3::ORIGIN,
                axis: unit(0.0, -1.0, 0.0),
                start,
                angle: phi,
            },
            line(end, Point3::ORIGIN),
        ];
        for (round, way, bar) in [
            (sector.clone(), "forward", [-1.8, 4.5]),
            (reversed(&sector), "reversed", [-4.5, 1.8]),
        ] {
            // the 8 starts: each piece's start, each piece's middle, a third of the way along
            // the arc and a quarter of the way along the first line
            let arc = (0..3)
                .find(|&k| matches!(round[k], Piece::Arc { .. }))
                .unwrap();
            let mut starts: Vec<(String, Vec<Piece>, Option<usize>)> = (0..3)
                .map(|s| {
                    let mut p = round.clone();
                    p.rotate_left(s);
                    (format!("from piece {s}"), p, None)
                })
                .collect();
            for (k, f) in [(0, 0.5), (1, 0.5), (2, 0.5), (arc, 1.0 / 3.0), (0, 0.25)] {
                starts.push((
                    format!("inside piece {k} at {f:.3}"),
                    started_inside(&round, k, f),
                    Some(k),
                ));
            }
            for (from, pieces, split) in starts {
                let what = format!("{deg} degrees, {way}, {from}");
                let m = sweep(
                    &region(&[polygon(&[
                        [bar[0], 0.0],
                        [bar[1], 0.0],
                        [bar[1], 1.0],
                        [bar[0], 1.0],
                    ])]),
                    &at_start(&pieces),
                    &path(&pieces),
                    &PLAIN,
                    &mut PlainCx::new().cx(&doc()),
                )
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let got = measure_to(&m.body, 1e-9).unwrap().volume;
                assert!((got - want).abs() <= 1e-5, "{what}: volume {got} vs {want}");
                assert_full(&m.body, &what);
                assert_eq!(m.body.shells().len(), 2, "{what}");
                let unmitred = m
                    .faces
                    .warnings
                    .iter()
                    .filter(|x| matches!(x.kind, WarningKind::CornerNotMitred { .. }))
                    .count();
                assert_eq!(unmitred, 0, "{what}");
                assert_eq!(m.faces.walls.len(), pieces.len(), "{what}");
                if split.is_some() {
                    assert_eq!(
                        m.faces.walls[0],
                        m.faces.walls[pieces.len() - 1],
                        "{what}: the split piece's halves name its walls"
                    );
                }
            }
        }
    }
}

/// The swept set of a bar `[a, b]` wide (across the path, `+y x` the tangent, as
/// [`at_start`] places it) and 1 high round the closed path of lines through `points` (in
/// the plane `y = 0`, by `(x, z)`), mitred at every corner: the union of each line's band
/// cut by its two corners' mitre lines, by the planar Boolean.
fn mitred_lines_area(points: &[[f64; 2]], [a, b]: [f64; 2]) -> f64 {
    let n = points.len();
    let unit2 = |p: [f64; 2], q: [f64; 2]| {
        let (dx, dz) = (q[0] - p[0], q[1] - p[1]);
        let l = fmath::hypot(dx, dz);
        [dx / l, dz / l]
    };
    let dot = |u: [f64; 2], v: [f64; 2]| u[0] * v[0] + u[1] * v[1];
    // the strip of `poly` where `(q - at) . keep >= 0`
    let clip = |poly: Vec<[f64; 2]>, at: [f64; 2], keep: [f64; 2]| {
        let side = |q: [f64; 2]| dot([q[0] - at[0], q[1] - at[1]], keep);
        let mut out = Vec::new();
        for i in 0..poly.len() {
            let (p, q) = (poly[i], poly[(i + 1) % poly.len()]);
            let (sp, sq) = (side(p), side(q));
            if sp >= 0.0 {
                out.push(p);
            }
            if (sp >= 0.0) != (sq >= 0.0) {
                let t = sp / (sp - sq);
                out.push([p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t]);
            }
        }
        out
    };
    let bands: Vec<Region> = (0..n)
        .map(|i| {
            let (p, q) = (points[i], points[(i + 1) % n]);
            let t = unit2(p, q);
            let tp = unit2(points[(i + n - 1) % n], p);
            let tn = unit2(q, points[(i + 2) % n]);
            // across: +y x (tx, 0, tz) = (tz, 0, -tx)
            let w = [t[1], -t[0]];
            let far = 100.0;
            let at = |base: [f64; 2], s: f64, o: f64| {
                [base[0] + t[0] * s + w[0] * o, base[1] + t[1] * s + w[1] * o]
            };
            let strip = vec![at(p, -far, a), at(q, far, a), at(q, far, b), at(p, -far, b)];
            let n0 = [tp[0] + t[0], tp[1] + t[1]];
            let n1 = [-(t[0] + tn[0]), -(t[1] + tn[1])];
            let band = clip(clip(strip, p, n0), q, n1);
            Region::new(
                band.iter()
                    .zip(band.iter().cycle().skip(1))
                    .map(|(&u, &v)| Segment::line(Point2::from(u), Point2::from(v)))
                    .collect(),
                vec![],
                doc().resolution(),
            )
            .unwrap()
        })
        .collect();
    let rest: Vec<&Region> = bands[1..].iter().collect();
    scx_planar::boolean(
        &[&bands[0]],
        &rest,
        scx_planar::RegionOp::Union,
        doc().resolution(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .iter()
    .map(|r| r.region.area())
    .sum()
}

/// PF4042: a bar round a pentagram (radius 8), a closed path of lines that crosses itself.
/// The walls built one body passing through itself where the bands of lines that are not
/// neighbours cross (the bar `[-1, 1]` 152.169 for 131.140, `[-8, 0]` 1593.535 for 1266.996,
/// each with 20 to 30 Full findings). Such a path is now cut at every corner, each line its
/// own run, and the runs united: the swept set mitred at every corner (by the planar Boolean
/// of the mitred bands, and by the review's scanline harness: 131.13980, 1266.99568,
/// 71.84448), Full clean, from a corner and from inside a line, both ways round. A bar on
/// the inside (`[0, 3]`), whose mitres meet, builds the same as before.
#[test]
fn a_bar_round_a_pentagram_is_the_swept_set_mitred_at_every_corner() {
    let star: Vec<[f64; 2]> = (0..5)
        .map(|k| {
            let a = TAU * f64::from(2 * k) / 5.0;
            [8.0 * fmath::cos(a), -8.0 * fmath::sin(a)]
        })
        .collect();
    let round: Vec<Piece> = (0..5)
        .map(|k| {
            let (p, q) = (star[k], star[(k + 1) % 5]);
            line(p3(p[0], 0.0, p[1]), p3(q[0], 0.0, q[1]))
        })
        .collect();
    for bar in [[-1.0, 1.0], [-8.0, 0.0], [0.0, 3.0]] {
        let want = mitred_lines_area(&star, bar);
        for (pieces, from) in [
            (round.clone(), "from a corner"),
            (started_inside(&round, 2, 0.5), "from inside a line"),
            (reversed(&round), "reversed"),
        ] {
            // reversed, the bar's sides swap: the same set is `[-b, -a]`
            let bar = if from == "reversed" {
                [-bar[1], -bar[0]]
            } else {
                bar
            };
            let what = format!("pentagram, bar {bar:?}, {from}");
            let m = sweep(
                &region(&[polygon(&[
                    [bar[0], 0.0],
                    [bar[1], 0.0],
                    [bar[1], 1.0],
                    [bar[0], 1.0],
                ])]),
                &at_start(&pieces),
                &path(&pieces),
                &PLAIN,
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap();
            let got = measure_to(&m.body, 1e-10).unwrap().volume;
            assert!(
                (got - want).abs() <= 1e-6 * want,
                "{what}: volume {got} vs {want}"
            );
            assert_full(&m.body, &what);
        }
    }
}

/// PF4039 on a path of lines: the thin triangle `(0, 0)`, `(12, 0)`, `(6, 1.5)` under bars
/// about as wide as its short sides' mitres allow. From a corner it builds (each line its own
/// run where its mitres meet, PF3982); started inside a line, the route was chosen for the
/// given pieces, so the walls took the path and refused one half of the split line
/// `MitresMeet`. The path is now restated from its first corner before the route is chosen:
/// every start builds the same body, the swept set mitred at every corner, Full clean.
#[test]
fn a_bar_round_a_thin_triangle_builds_the_same_body_from_any_start() {
    let corners = [[0.0, 0.0], [12.0, 0.0], [6.0, 1.5]];
    let round: Vec<Piece> = (0..3)
        .map(|k| {
            let (p, q) = (corners[k], corners[(k + 1) % 3]);
            line(p3(p[0], 0.0, p[1]), p3(q[0], 0.0, q[1]))
        })
        .collect();
    for bar in [[-0.5, 0.5], [0.0, 0.5], [-0.5, 0.0], [-0.6, 0.5]] {
        let want = mitred_lines_area(&corners, bar);
        let mut starts: Vec<(String, Vec<Piece>)> = (0..3)
            .map(|s| {
                let mut p = round.clone();
                p.rotate_left(s);
                (format!("from corner {s}"), p)
            })
            .collect();
        for (k, f) in [(0, 0.5), (1, 0.5), (2, 0.5), (1, 1.0 / 3.0), (0, 0.25)] {
            starts.push((
                format!("inside line {k} at {f:.3}"),
                started_inside(&round, k, f),
            ));
        }
        for (from, pieces) in starts {
            let what = format!("thin triangle, bar {bar:?}, {from}");
            let m = sweep(
                &region(&[polygon(&[
                    [bar[0], 0.0],
                    [bar[1], 0.0],
                    [bar[1], 1.0],
                    [bar[0], 1.0],
                ])]),
                &at_start(&pieces),
                &path(&pieces),
                &PLAIN,
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let got = measure_to(&m.body, 1e-10).unwrap().volume;
            assert!(
                (got - want).abs() <= 1e-6 * want,
                "{what}: volume {got} vs {want}"
            );
            assert_full(&m.body, &what);
            assert_eq!(m.faces.walls.len(), pieces.len(), "{what}");
        }
    }
}

/// PF4125: the sector at 296 degrees under the bar `[-1.8, 4.5]`, started a hair more than the
/// zone along its first line, both ways round, placed at the origin and far from it (turned
/// 0.7 about `(1, 2, 3)` and moved to `(3000, 2000, -4000)`). The short half of the split
/// line has a tangent known only to the coordinates' rounding over its length: far out it
/// came out about 1e-7 off the long half's, past the G1 rule, so the split was read as a
/// corner and the sweep built 241.259 for 275.807, Full clean. The halves are now one line
/// where their joint lies on the line through their ends to the coordinates' rounding, in any
/// frame: every placement builds the swept set to 1e-5, Full clean, as the corner start does.
#[test]
fn a_sector_started_a_zone_from_a_corner_builds_the_swept_set_far_from_the_origin() {
    let (radius, phi) = (5.0_f64, f64::to_radians(296.0));
    let start = p3(radius, 0.0, 0.0);
    let end = p3(radius * fmath::cos(phi), 0.0, radius * fmath::sin(phi));
    let sector = vec![
        line(Point3::ORIGIN, start),
        Piece::Arc {
            centre: Point3::ORIGIN,
            axis: unit(0.0, -1.0, 0.0),
            start,
            angle: phi,
        },
        line(end, Point3::ORIGIN),
    ];
    let axis = Vec3::new(1.0, 2.0, 3.0);
    let far = Vec3::new(3000.0, 2000.0, -4000.0);
    let place = |p: Point3, moved: bool| {
        if moved {
            turned_about(p, Point3::ORIGIN, axis, 0.7) + far
        } else {
            p
        }
    };
    let placed = |pieces: &[Piece], moved: bool| -> Vec<Piece> {
        pieces
            .iter()
            .map(|p| match *p {
                Piece::Line { from, to } => line(place(from, moved), place(to, moved)),
                Piece::Arc {
                    centre,
                    axis: a,
                    start,
                    angle,
                } => {
                    let tip = turned_about(Point3::ORIGIN + a.as_vec(), Point3::ORIGIN, axis, 0.7);
                    Piece::Arc {
                        centre: place(centre, moved),
                        axis: if moved {
                            (tip - Point3::ORIGIN).normalized().unwrap()
                        } else {
                            a
                        },
                        start: place(start, moved),
                        angle,
                    }
                }
                Piece::Helix { .. } => unreachable!("lines and arcs"),
            })
            .collect()
    };
    let want = 275.806_533;
    for (round, way, bar) in [
        (sector.clone(), "forward", [-1.8, 4.5]),
        (reversed(&sector), "reversed", [-4.5, 1.8]),
    ] {
        for moved in [false, true] {
            for (k, gap) in [(0, 1.000_01e-5), (2, 1.000_01e-5), (0, 1.5e-5)] {
                let f = gap / 5.0;
                let pieces = placed(&started_inside(&round, k, f), moved);
                let what = format!("{way}, line {k} at {gap}, moved {moved}");
                // the bar's thickness along `+y` as placed
                let up = if moved {
                    turned_about(p3(0.0, 1.0, 0.0), Point3::ORIGIN, axis, 0.7) - Point3::ORIGIN
                } else {
                    Vec3::new(0.0, 1.0, 0.0)
                };
                let t = pieces[0].tangents().unwrap().0.as_vec();
                let Piece::Line { from, .. } = pieces[0] else {
                    unreachable!("a line first")
                };
                let frame = Frame::new(from, t, up.cross(t)).unwrap();
                let m = sweep(
                    &region(&[polygon(&[
                        [bar[0], 0.0],
                        [bar[1], 0.0],
                        [bar[1], 1.0],
                        [bar[0], 1.0],
                    ])]),
                    &frame,
                    &path(&pieces),
                    &PLAIN,
                    &mut PlainCx::new().cx(&doc()),
                )
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let got = measure_to(&m.body, 1e-10).unwrap().volume;
                assert!((got - want).abs() <= 1e-5, "{what}: volume {got} vs {want}");
                assert_full(&m.body, &what);
            }
        }
    }
}

/// sweep-star-review-1 (PF4125): the square of side 10 in `(x, z)` with a chamfer 1.35e-5 long
/// at 42 degrees cut across its first corner, from `S = (-9e-6, 1e-5)` to the corner `A`, the
/// path started at `S` (the chamfer first) or at `A` (the chamfer last), under the bars
/// `[0, 3]` and `[0, 6]`, at the origin and turned 0.7 about `(1, 2, 3)` and moved to
/// `(3000, 2000, -4000)`. The side into `S` and the chamfer, or the chamfer and the side out
/// of `A`, join within the zone of the line through their outer ends; the first PF4125 tip
/// joined them, sweeping a sharp square (156.0 for 154.4619 under `[0, 3]`, 384.0 for
/// 377.8475 under `[0, 6]`), Full clean. Two lines join only where their joint is on that
/// line to the coordinates' rounding, so the chamfer stays a piece and every placement builds
/// the swept set (an independent truth: the union of each piece's band cut by its corners'
/// mitre lines, integrated exactly), Full clean, as main and the pin do.
#[test]
fn a_square_with_a_chamfer_a_zone_long_keeps_the_chamfer_from_either_start() {
    let corners = [
        [-9e-6, 1e-5],
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
    ];
    let axis = Vec3::new(1.0, 2.0, 3.0);
    let far = Vec3::new(3000.0, 2000.0, -4000.0);
    let place = |q: [f64; 2], moved: bool| {
        let p = p3(q[0], 0.0, q[1]);
        if moved {
            turned_about(p, Point3::ORIGIN, axis, 0.7) + far
        } else {
            p
        }
    };
    for (bar, want) in [
        ([0.0, 3.0], 154.461_892_596_702_2),
        ([0.0, 6.0], 377.847_549_665_043_2),
    ] {
        for (start, from) in [("S", 0), ("A", 1)] {
            for moved in [false, true] {
                let pieces: Vec<Piece> = (0..corners.len())
                    .map(|k| {
                        let i = (from + k) % corners.len();
                        let j = (i + 1) % corners.len();
                        line(place(corners[i], moved), place(corners[j], moved))
                    })
                    .collect();
                let what = format!("bar {bar:?}, from {start}, moved {moved}");
                let up = if moved {
                    turned_about(p3(0.0, 1.0, 0.0), Point3::ORIGIN, axis, 0.7) - Point3::ORIGIN
                } else {
                    Vec3::new(0.0, 1.0, 0.0)
                };
                let t = pieces[0].tangents().unwrap().0.as_vec();
                let frame = Frame::new(place(corners[from], moved), t, up.cross(t)).unwrap();
                let m = sweep(
                    &region(&[polygon(&[
                        [bar[0], 0.0],
                        [bar[1], 0.0],
                        [bar[1], 1.0],
                        [bar[0], 1.0],
                    ])]),
                    &frame,
                    &path(&pieces),
                    &PLAIN,
                    &mut PlainCx::new().cx(&doc()),
                )
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let got = measure_to(&m.body, 1e-10).unwrap().volume;
                assert!((got - want).abs() <= 1e-6, "{what}: volume {got} vs {want}");
                assert_full(&m.body, &what);
                assert_eq!(m.faces.walls.len(), pieces.len(), "{what}");
            }
        }
    }
}

/// What a refusal names along its path: its kind, the pieces, the corners and the
/// fractions of the path it gives.
fn refusal_names(e: &MakeError) -> (&'static str, Vec<usize>, Vec<usize>, Vec<f64>) {
    match *e {
        MakeError::Refused(Refusal::TightArc { piece, .. }) => {
            ("TightArc", vec![piece], vec![], vec![])
        }
        MakeError::Refused(Refusal::MitresMeet { piece }) => {
            ("MitresMeet", vec![piece], vec![], vec![])
        }
        MakeError::Refused(Refusal::ShortPiece { piece, .. }) => {
            ("ShortPiece", vec![piece], vec![], vec![])
        }
        MakeError::Refused(Refusal::ArcTurn { piece, .. }) => {
            ("ArcTurn", vec![piece], vec![], vec![])
        }
        MakeError::Refused(Refusal::MitreCrossing { corner, .. }) => {
            ("MitreCrossing", vec![], vec![corner], vec![])
        }
        MakeError::Refused(Refusal::MeetsItself { first, second }) => {
            ("MeetsItself", vec![], vec![], vec![first, second])
        }
        MakeError::Unsupported(Unsupported::CornerWallLost { piece }) => {
            ("CornerWallLost", vec![piece], vec![], vec![])
        }
        MakeError::Unsupported(Unsupported::EndsWallLost { piece }) => {
            ("EndsWallLost", vec![piece], vec![], vec![])
        }
        MakeError::Unsupported(Unsupported::CornerOnArc { corner }) => {
            ("CornerOnArc", vec![], vec![corner], vec![])
        }
        _ => panic!("a refusal this test does not read: {e:?}"),
    }
}

/// The point of `path` at its fraction `f`.
fn point_at(path: &Path, f: f64) -> Point3 {
    scx_make::frames(path, &[scx_make::Stop::At(f)]).unwrap()[0].at
}

/// A refusal case: its name, the closed path, the section's loops.
type RefusalCase = (&'static str, Vec<Piece>, Vec<Vec<Seg>>);

/// PF4361 and PF4369: sections not mirrored about a closed path with corners, past a bend's
/// axis, which the walls refused (`TightArc`, `MitresMeet`) and the pin's `cornered` builds to
/// the mitre-trimmed body: each run is swept with its leads and cut at its corners by the
/// mitre (the pin's `mitre_cutter` box), the bend's run by sides too. Each from every start,
/// the way given (`f` as built, `r` reversed). The truth is the pin's figure, which the
/// independent offset-ring integration of the mitre-trimmed body (sweep-short-1's) matches
/// to its own error; holed bars are a bar `w` each side holed from `-w/2` to `w/5` over
/// heights 0.3 to 0.7. Before, each was refused but the triangle's tip under `[-1, 2.5]`
/// (PF4369), built 71.699691, its by-sides run cut by its leads' parts alone, over the mitre's
/// 71.555323.
#[test]
fn an_unmirrored_section_past_a_bend_round_a_cornered_path_is_cut_by_the_mitre() {
    let bar = |a: f64, b: f64| polygon(&[[a, 0.0], [b, 0.0], [b, 1.0], [a, 1.0]]);
    let holed = |w: f64| {
        vec![
            bar(-w, w),
            polygon(&[
                [-0.5 * w, 0.3],
                [-0.5 * w, 0.7],
                [0.2 * w, 0.7],
                [0.2 * w, 0.3],
            ]),
        ]
    };
    let l = filleted(
        &[
            [0.0, 0.0],
            [0.0, 12.0],
            [5.0, 12.0],
            [5.0, 5.0],
            [12.0, 5.0],
            [12.0, 0.0],
        ],
        &[0.0, 2.0, 0.0, 1.0, 0.0, 0.0],
    );
    let tri = filleted(&[[0.0, 0.0], [5.0, 8.66], [10.0, 0.0]], &[0.0, 2.0, 0.0]);
    let d = d_with_legs(1.0, &[]);
    for (what, round, loops, want) in [
        (
            "tri tip, bar [-1, 2.5]",
            tri.clone(),
            vec![bar(-1.0, 2.5)],
            71.555_323_396_271,
        ),
        (
            "tri tip, bar [0.75, 2.5]",
            tri.clone(),
            vec![bar(0.75, 2.5)],
            21.876_089_404_451,
        ),
        ("tri tip, holed 2.5", tri, holed(2.5), 114.679_631_526_133),
        (
            "D legs 1, bar [-0.4, 1]",
            d.clone(),
            vec![bar(-0.4, 1.0)],
            14.196_990_515_544,
        ),
        ("D legs 1, holed 1", d, holed(1.0), 20.827_131_836_898),
        (
            "L reversed, bar [-0.6, 1.5]",
            reversed(&l),
            vec![bar(-0.6, 1.5)],
            105.602_366_399_657,
        ),
        ("L, holed 1.5", l, holed(1.5), 119.708_313_110_242),
    ] {
        for k in 0..round.len() {
            let mut pieces = round.clone();
            pieces.rotate_left(k);
            let what = format!("{what}, from piece {k}");
            let made = sweep(
                &region(&loops),
                &at_start(&pieces),
                &path(&pieces),
                &PLAIN,
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert!(
                made.faces.warnings.is_empty(),
                "{what}: {:?}",
                made.faces.warnings
            );
            let b = made.body;
            assert_full(&b, &what);
            assert!(b.removed().is_empty(), "{what}: {:?}", b.removed());
            let m = measure_to(&b, 1e-12).unwrap();
            assert!(
                (m.volume - want).abs() <= m.error.volume + 1e-9 * want,
                "{what}: {} vs {want}",
                m.volume
            );
        }
    }
}

/// PF4361: a bar 3 each side holed 1 each side of its middle (from 0.25 to 0.75 of its
/// height 1) round an L of lines (10 x 10, a 6 x 6 notch), from every start both ways. The
/// section is not mirrored about the path (its hole is) and its lines' mitres meet, so the
/// walls refused it `MitresMeet`; the pin's `cornered` cuts every corner and builds it, as
/// scx now does where every run is cut by the mitre at each of its cut corners. The truth:
/// each section point runs the mitred offset of the path through it, of length `36 + 8x`
/// round this L (five convex corners, one concave), and the section is centred, so the
/// volume is the path's length times the section's area, `36 x 5 = 180` (the pin's 180).
#[test]
fn a_holed_bar_round_an_l_of_lines_is_mitred() {
    let c = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 4.0],
        [4.0, 4.0],
        [4.0, 10.0],
        [0.0, 10.0],
    ];
    let ell: Vec<Piece> = (0..6)
        .map(|k| {
            line(
                p3(c[k][0], 0.0, c[k][1]),
                p3(c[(k + 1) % 6][0], 0.0, c[(k + 1) % 6][1]),
            )
        })
        .collect();
    let loops = [
        polygon(&[[-3.0, 0.0], [3.0, 0.0], [3.0, 1.0], [-3.0, 1.0]]),
        polygon(&[[-1.0, 0.25], [-1.0, 0.75], [1.0, 0.75], [1.0, 0.25]]),
    ];
    for (way, round) in [("forward", ell.clone()), ("back", reversed(&ell))] {
        for k in 0..round.len() {
            let mut pieces = round.clone();
            pieces.rotate_left(k);
            let what = format!("{way}, from piece {k}");
            let b = sweep(
                &region(&loops),
                &at_start(&pieces),
                &path(&pieces),
                &PLAIN,
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
            assert_full(&b, &what);
            assert!(b.removed().is_empty(), "{what}: {:?}", b.removed());
            let m = measure_to(&b, 1e-13).unwrap();
            assert!(
                (m.volume - 180.0).abs() <= m.error.volume + 1e-11,
                "{what}: {}",
                m.volume
            );
        }
    }
}

/// PF4039 review item 1: a closed path started inside a piece is swept as from its first
/// corner, the piece whole; where that sweep is refused, the refusal names the pieces,
/// corners and fractions of the path as given, as the faces of a built sweep do. Each case
/// is refused from the corner after the split (the restated path, given as such); started
/// inside piece `k` of `round`, the refusal is of the same kind and names the same pieces
/// (either half names the split piece), the same corners (each by the piece it starts) and
/// the same points of the path: `MeetsItself` (a holed bar round the pentagram), from the middle
/// and a third of the way along every piece. (A holed bar round an L of lines was the `MitresMeet` case here; it is
/// built since PF4361, [`a_holed_bar_round_an_l_of_lines_is_mitred`]. The cases still refused
/// `MitresMeet` in the sr3 census, bars to one side round the D on legs 1, have two lines whose
/// mitres meet, and the refusal names the first met from the start, so no one piece.) Before, the restated path's
/// numbers came back as they were.
#[test]
fn a_refused_sweep_started_inside_a_piece_names_the_given_pieces() {
    let bar = |a: f64, b: f64| polygon(&[[a, 0.0], [b, 0.0], [b, 1.0], [a, 1.0]]);
    let star: Vec<Piece> = (0..5)
        .map(|k| {
            let at = |j: usize| {
                let a = TAU * f64::from(u32::try_from(2 * j).unwrap()) / 5.0;
                p3(8.0 * fmath::cos(a), 0.0, -8.0 * fmath::sin(a))
            };
            line(at(k), at(k + 1))
        })
        .collect();
    let hole = |a: f64, b: f64| polygon(&[[a, 0.25], [a, 0.75], [b, 0.75], [b, 0.25]]);
    let cases: Vec<RefusalCase> = vec![(
        "pentagram, holed bar",
        star,
        vec![bar(-1.0, 1.0), hole(-0.5, 0.5)],
    )];
    for (name, round, loops) in cases {
        let n = round.len();
        for k in 0..n {
            for f in [0.5, 1.0 / 3.0] {
                let what = format!("{name}, inside piece {k} at {f:.3}");
                let mut restated = round.clone();
                restated.rotate_left(k + 1);
                let given = started_inside(&round, k, f);
                let want = refusal(&loops, &at_start(&restated), &restated);
                let got = refusal(&loops, &at_start(&given), &given);
                let (wk, wp, wc, wf) = refusal_names(&want);
                let (gk, gp, gc, gf) = refusal_names(&got);
                assert_eq!(gk, wk, "{what}: {got:?} vs {want:?}");
                // each piece by its index in `round`
                let of_given = |g: usize| if g == 0 || g == n { k } else { (k + g) % n };
                let of_restated = |q: usize| (k + 1 + q) % n;
                assert_eq!(
                    gp.iter().map(|&g| of_given(g)).collect::<Vec<_>>(),
                    wp.iter().map(|&q| of_restated(q)).collect::<Vec<_>>(),
                    "{what}: pieces, {got:?} vs {want:?}"
                );
                // each corner by the piece of `round` it starts
                assert_eq!(
                    gc.iter().map(|&j| (k + 1 + j) % n).collect::<Vec<_>>(),
                    wc.iter().map(|&c| (k + 2 + c) % n).collect::<Vec<_>>(),
                    "{what}: corners, {got:?} vs {want:?}"
                );
                let (gpath, rpath) = (path(&given), path(&restated));
                assert_eq!(gf.len(), wf.len(), "{what}");
                assert!(gf.windows(2).all(|w| w[0] <= w[1]), "{what}: {got:?}");
                let mut gpts: Vec<Point3> = gf.iter().map(|&x| point_at(&gpath, x)).collect();
                let mut wpts: Vec<Point3> = wf.iter().map(|&x| point_at(&rpath, x)).collect();
                // the pair is kept in order along each path, so compare as a set
                let key = |p: &Point3| (p.x, p.z);
                gpts.sort_by(|a, b| key(a).partial_cmp(&key(b)).unwrap());
                wpts.sort_by(|a, b| key(a).partial_cmp(&key(b)).unwrap());
                for (g, w) in gpts.iter().zip(&wpts) {
                    assert!(g.distance(*w) <= 1e-9, "{what}: fraction at {g:?} vs {w:?}");
                }
            }
        }
    }
}

/// The sector of 296 degrees (radius 5) under a bar that reaches 4.5 towards its axis and 1.8 out, 1
/// high, started inside each of its pieces, both ways round. Each lead past the arc comes back into the
/// arc's sweep, which was refused `TightArc`; what they share counts once. The volume is the area of
/// the union of the swept bands and the corner squares, integrated line by line.
#[test]
fn a_sector_whose_leads_come_back_is_whole_from_every_start() {
    let bar = |a: f64, b: f64| polygon(&[[a, 0.0], [b, 0.0], [b, 1.0], [a, 1.0]]);
    let (radius, phi) = (5.0_f64, f64::to_radians(296.0));
    let start = p3(radius, 0.0, 0.0);
    let end = p3(radius * fmath::cos(phi), 0.0, radius * fmath::sin(phi));
    let sector = vec![
        line(Point3::ORIGIN, start),
        Piece::Arc {
            centre: Point3::ORIGIN,
            axis: unit(0.0, -1.0, 0.0),
            start,
            angle: phi,
        },
        line(end, Point3::ORIGIN),
    ];
    for (round, bar) in [
        (reversed(&sector), bar(-1.8, 4.5)),
        (sector, bar(-4.5, 1.8)),
    ] {
        for k in 0..round.len() {
            for f in [0.5, 1.0 / 3.0] {
                let what = format!("inside piece {k} at {f:.3}");
                let given = started_inside(&round, k, f);
                let made = sweep(
                    &region(core::slice::from_ref(&bar)),
                    &at_start(&given),
                    &path(&given),
                    &PLAIN,
                    &mut PlainCx::new().cx(&doc()),
                )
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let got = measure_to(&made.body, 1e-9).unwrap().volume;
                assert!((got - 140.588).abs() < 1e-3, "{what}: {got}");
                assert_full(&made.body, &what);
            }
        }
    }
}

/// PF4040: the sector of PF3954 (radius 5) under a bar mitred at its arc's corners, the bar
/// `[-1, 4.5]` or `[0, 4.5]` (4.5 on the loop's outside), opened past 285 degrees. The arc's
/// two leads cross in the gap there, so the boxes took each corner's outer wedge from the
/// other: main (as the pin) came out short with no warning (239.99 for 254.38 at 296 and
/// `[-1, 4.5]`), refused `CornerWallLost` at 305 and failed `Seeds` at 296 under `[0, 4.5]`.
/// Each lead is now swept alone and the arc's run cut by both mitres; the radii's leads keep
/// their mitre cuts, which reach the other radius's band only past the apex's mitre. The
/// truth is the mitre-trimmed body (each section point running along its piece's offset from
/// where it first crosses the corner's mitre plane), 1 high, by scanline integration (to 1e-8;
/// it gives main's own figures where main builds the mitre, up to 280 degrees): no corner is
/// unmitred. Under `[-1, 4.5]` that is 0.0222 short of the body whose runs meet on the
/// parabolas inside the arc's corners (`right`), where it is cut (PF11426); under `[0, 4.5]`,
/// outside them, it is right.
#[test]
fn a_bar_round_a_sector_whose_arc_leads_cross_in_the_gap_is_mitred() {
    for (deg, bar, want, right) in [
        (285.0_f64, [-1.0, 4.5], 252.973_284, 252.995_522),
        (296.0, [-1.0, 4.5], 254.381_421, 254.403_659),
        (305.0, [-1.0, 4.5], 254.040_537, 254.062_774),
        (290.0, [0.0, 4.5], 221.709_967, 221.709_967),
        (296.0, [0.0, 4.5], 221.639_672, 221.639_672),
        (302.5, [0.0, 4.5], 220.836_759, 220.836_759),
    ] {
        let (radius, phi) = (5.0_f64, f64::to_radians(deg));
        let start = p3(radius, 0.0, 0.0);
        let end = p3(radius * fmath::cos(phi), 0.0, radius * fmath::sin(phi));
        let sector = vec![
            line(Point3::ORIGIN, start),
            Piece::Arc {
                centre: Point3::ORIGIN,
                axis: unit(0.0, -1.0, 0.0),
                start,
                angle: phi,
            },
            line(end, Point3::ORIGIN),
        ];
        for (round, way, bar) in [
            (sector.clone(), "forward", bar),
            (reversed(&sector), "reversed", [-bar[1], -bar[0]]),
        ] {
            for s in 0..round.len() {
                let mut pieces = round.clone();
                pieces.rotate_left(s);
                let what = format!("{deg} degrees, {bar:?}, {way}, from piece {s}");
                let made = sweep(
                    &region(&[polygon(&[
                        [bar[0], 0.0],
                        [bar[1], 0.0],
                        [bar[1], 1.0],
                        [bar[0], 1.0],
                    ])]),
                    &at_start(&pieces),
                    &path(&pieces),
                    &PLAIN,
                    &mut PlainCx::new().cx(&doc()),
                );
                if right > want {
                    whole_at_the_corner(made, want, right, &what);
                    continue;
                }
                let m = made.unwrap();
                let got = measure_to(&m.body, 1e-9).unwrap().volume;
                assert!((got - want).abs() <= 1e-5, "{what}: volume {got} vs {want}");
                assert_full(&m.body, &what);
                let unmitred = m
                    .faces
                    .warnings
                    .iter()
                    .filter(|x| matches!(x.kind, WarningKind::CornerNotMitred { .. }))
                    .count();
                assert_eq!(unmitred, 0, "{what}");
            }
        }
    }
}

/// PF6821 (PF4065): a closed arch, its half turn of radius 2 and its base straight, by (2, -1)
/// (a reflex V into the arch) or by (2, -8), under the bar `[-2.5, 2.5]`. The arch is 4 wide and
/// the bar reaches 2.5 in from each side, so the body is the whole of the mitred outline: the
/// half disc of radius 4.5 and the strip 9 wide under it, down to the base's offset by 2.5.
/// The pin builds 97.904741, 86.068716 and 114.524976 (docs/12 `arch-under-a-wide-bar-short`).
#[test]
fn a_bar_wider_than_the_arch_it_goes_round_fills_it() {
    let disc = 81.0 * PI / 8.0;
    let below = |m: f64| disc + 9.0 * (6.0 + 2.5 * (1.0 + m * m).sqrt()) + 2.25 * m;
    for (via, want) in [
        (None, disc + 76.5),
        (
            Some(-1.0),
            disc + 9.0 * (6.0 + 2.5 * 7.25_f64.sqrt()) + 5.625,
        ),
        (Some(-8.0), disc + 9.0 * (6.0 + 2.5 * 2.0_f64.sqrt()) - 2.25),
        // a side of the V rises by `m` for each unit across
        (Some(-2.0), below(2.0)),
        (Some(-3.0), below(1.5)),
        (Some(-4.0), below(1.0)),
        (Some(-5.0), below(0.5)),
        (Some(-5.5), below(0.25)),
        (Some(-7.0), below(-0.5)),
    ] {
        let (foot, far) = (p3(0.0, 0.0, -6.0), p3(4.0, 0.0, -6.0));
        let mut pieces = vec![
            line(foot, Point3::ORIGIN),
            Piece::Arc {
                centre: p3(2.0, 0.0, 0.0),
                axis: unit(0.0, 1.0, 0.0),
                start: Point3::ORIGIN,
                angle: PI,
            },
            line(p3(4.0, 0.0, 0.0), far),
        ];
        match via {
            None => pieces.push(line(far, foot)),
            Some(z) => pieces.extend([line(far, p3(2.0, 0.0, z)), line(p3(2.0, 0.0, z), foot)]),
        }
        let what = format!("base by {via:?}");
        let m = sweep(
            &region(&[polygon(&[[-2.5, 0.0], [2.5, 0.0], [2.5, 1.0], [-2.5, 1.0]])]),
            &at_start(&pieces),
            &path(&pieces),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        let got = measure_to(&m.body, 1e-9).unwrap().volume;
        assert!((got - want).abs() <= 1e-6, "{what}: volume {got} vs {want}");
        assert_full(&m.body, &what);
    }
}

/// PF4155: the sector of PF4040 under the bar `[-1, 4.5]` with the hole `[0.5, 3]` by
/// `[0.3, 0.7]`. A holed bar kept main's boxes, which take each arc corner's wedge from the
/// other lead: 196.2585 at 296 degrees with no warning, as an earlier pin gave (the pin now
/// refuses it). The outer loop decides the route, as for the plain bar. The runs meet on
/// parabolas inside the arc's corners and are cut there (PF11426). The truth: each layer's area,
/// where each side of the path keeps what is no nearer the side next to it, the strips united as
/// polygons and refined (no kernel code; it gives the plain bars' known areas to 1e-6). Beside it
/// the mitre-trimmed body by scanline integration, about 0.02 short.
#[test]
fn a_holed_bar_round_a_sector_whose_arc_leads_cross_in_the_gap_is_whole() {
    for (deg, flat, want) in [
        (280.0_f64, 206.063, 206.086_001),
        (283.0, 206.622, 206.646_088),
        (290.0, 207.643, 207.664_227),
        (296.0, 208.109, 208.133_152),
        (300.0, 208.158, 208.179_195),
        (302.5, 208.056, 208.075_896),
    ] {
        let (radius, phi) = (5.0_f64, f64::to_radians(deg));
        let start = p3(radius, 0.0, 0.0);
        let end = p3(radius * fmath::cos(phi), 0.0, radius * fmath::sin(phi));
        let sector = vec![
            line(Point3::ORIGIN, start),
            Piece::Arc {
                centre: Point3::ORIGIN,
                axis: unit(0.0, -1.0, 0.0),
                start,
                angle: phi,
            },
            line(end, Point3::ORIGIN),
        ];
        for s in 0..sector.len() {
            let mut pieces = sector.clone();
            pieces.rotate_left(s);
            let what = format!("{deg} degrees, from piece {s}");
            let made = sweep(
                &region(&[
                    polygon(&[[-1.0, 0.0], [4.5, 0.0], [4.5, 1.0], [-1.0, 1.0]]),
                    polygon(&[[0.5, 0.3], [0.5, 0.7], [3.0, 0.7], [3.0, 0.3]]),
                ]),
                &at_start(&pieces),
                &path(&pieces),
                &PLAIN,
                &mut PlainCx::new().cx(&doc()),
            );
            whole_at_the_corner(made, flat, want, &what);
        }
    }
}

/// PF4040 fix round (mitre-arc-fix-1): the leads of a run past defined mitres may reach each
/// other's padded part while the boxes take nothing of the body: the sector at 280 degrees
/// under `[-1, 4.5]` (4.5 on the loop's outside), and at 270 degrees under the wide bar
/// `[0, 8]`. There the run keeps main's boxes, as main builds it, from every start: each
/// piece's start, the middle of each piece and a quarter along the first line, both ways.
/// The first PF4040 route swept those leads alone too, 22% dearer at 280 degrees and, at
/// 270 degrees under `[0, 8]` started inside a radius, refused `MitresMeet` where main built
/// the truth. The truth is the mitre-trimmed body, 1 high, by scanline integration (to 1e-8),
/// as in `a_bar_round_a_sector_whose_arc_leads_cross_in_the_gap_is_mitred`. At 280 degrees that
/// is 0.0222 short of the body whose runs meet on the parabolas inside the arc's corners
/// (`right`), which is built from every start (PF11426).
#[test]
fn a_bar_round_a_sector_whose_boxes_take_no_lead_keeps_the_boxes_from_any_start() {
    for (deg, bar, want, right) in [
        (280.0_f64, [-1.0, 4.5], 251.879_352, 251.901_587),
        (270.0, [0.0, 8.0], 483.292_013, 483.292_013),
    ] {
        let (radius, phi) = (5.0_f64, f64::to_radians(deg));
        let start = p3(radius, 0.0, 0.0);
        let end = p3(radius * fmath::cos(phi), 0.0, radius * fmath::sin(phi));
        let sector = vec![
            line(Point3::ORIGIN, start),
            Piece::Arc {
                centre: Point3::ORIGIN,
                axis: unit(0.0, -1.0, 0.0),
                start,
                angle: phi,
            },
            line(end, Point3::ORIGIN),
        ];
        for (round, way, bar) in [
            (sector.clone(), "forward", bar),
            (reversed(&sector), "reversed", [-bar[1], -bar[0]]),
        ] {
            let mut starts: Vec<(String, Vec<Piece>)> = (0..round.len())
                .map(|s| {
                    let mut p = round.clone();
                    p.rotate_left(s);
                    (format!("from piece {s}"), p)
                })
                .collect();
            for (k, f) in [(0, 0.5), (1, 0.5), (2, 0.5), (0, 0.25)] {
                starts.push((
                    format!("inside piece {k} at {f}"),
                    started_inside(&round, k, f),
                ));
            }
            for (from, pieces) in starts {
                let what = format!("{deg} degrees, {bar:?}, {way}, {from}");
                let made = sweep(
                    &region(&[polygon(&[
                        [bar[0], 0.0],
                        [bar[1], 0.0],
                        [bar[1], 1.0],
                        [bar[0], 1.0],
                    ])]),
                    &at_start(&pieces),
                    &path(&pieces),
                    &PLAIN,
                    &mut PlainCx::new().cx(&doc()),
                );
                if right > want {
                    whole_at_the_corner(made, want, right, &what);
                    continue;
                }
                let m = made.unwrap();
                let got = measure_to(&m.body, 1e-9).unwrap().volume;
                assert!((got - want).abs() <= 1e-5, "{what}: volume {got} vs {want}");
                assert_full(&m.body, &what);
                assert!(
                    m.faces.warnings.is_empty(),
                    "{what}: {:?}",
                    m.faces.warnings
                );
            }
        }
    }
}

/// The Full check of `b` finds nothing and leaves nothing undecided, one solid.
#[track_caller]
fn full_clean(b: &Brep) {
    let r = scx_check::check(b, &mut PlainCx::new().cx(&doc()), scx_check::Scope::Full).unwrap();
    assert!(r.list.is_empty() && r.undecided.is_empty(), "{r:?}");
    assert_eq!(r.class, scx_check::Class::Solid);
}

/// Line `[0, 0, 0] -> [0, 0, l]` up `+z`, three quarters of a turn of radius `rho` about
/// `+y` round `[rho, 0, l]` to `[rho, 0, l - rho]` heading `-x`, then `t` along `-x`: the last
/// leg runs back square across the first at height `l - rho`.
fn hook(l: f64, rho: f64, t: f64) -> Vec<Piece> {
    vec![
        line(Point3::ORIGIN, p3(0.0, 0.0, l)),
        Piece::Arc {
            centre: p3(rho, 0.0, l),
            axis: unit(0.0, 1.0, 0.0),
            start: p3(0.0, 0.0, l),
            angle: 3.0 * FRAC_PI_2,
        },
        line(p3(rho, 0.0, l - rho), p3(rho - t, 0.0, l - rho)),
    ]
}

/// PF4127: a square section carried round three quarters of a turn and back across the leg
/// it set out along sweeps that leg twice where the legs cross. The path is swept in halves
/// and united (the self-clearance guard does not prove its sections apart, `ends::plain`),
/// so the body is the swept set: the legs and the bend by Pappus, less the block the legs
/// share once (`w` by `w` by `h`, the legs square to each other). The pin (22ba5d37ce)
/// builds the walls through each other, its volume the plain sum `w h (l + t + 3 pi rho / 2)`
/// (`docs/12` `sweep-overlaps-itself`); main built them too, Full finding `FacesCross`.
#[test]
fn a_section_carried_back_across_its_own_leg_sweeps_the_swept_set() {
    for (ox, oy) in [(0.0, 0.0), (1.5, 0.3)] {
        let (w, h, rho, l, t) = (2.0, 1.0, 5.0, 10.0, 10.0);
        let rect = polygon(&[
            [ox - w / 2.0, oy - h / 2.0],
            [ox + w / 2.0, oy - h / 2.0],
            [ox + w / 2.0, oy + h / 2.0],
            [ox - w / 2.0, oy + h / 2.0],
        ]);
        let (b, _) = make(&[rect], &hook(l, rho, t));
        full_clean(&b);
        // the bend's centroid runs `rho - ox` from its axis (the profile's +x faces it)
        let want = w * h * (l + t + 3.0 * FRAC_PI_2 * (rho - ox)) - w * w * h;
        let m = measure_to(&b, 1e-10).unwrap();
        assert_within(m.volume, m.error.volume, want, "volume");
    }
}

/// `profile` swept along `pieces`, a path in the plane `y = 0` from `plain()` that ends in a line,
/// and the same tube walked from its other end, each with the full check clean and every face of
/// the body named by a wall or a cap. The second's pieces are in the order of the first, and its
/// caps are too.
#[track_caller]
fn both_ways(profile: &[[f64; 2]], pieces: &[Piece]) -> [(Brep, SweepFaces); 2] {
    let back = reversed(pieces);
    let Piece::Line { from, to } = back[0] else {
        panic!("a line last")
    };
    // the profile's x axis is square to the path in its plane, its y axis kept
    let there = Frame::new(from, to - from, Vec3::Y.cross(from - to)).unwrap();
    let mirrored: Vec<[f64; 2]> = profile.iter().map(|&[x, y]| [x, -y]).collect();
    let ways = [
        (plain(), profile.to_vec(), pieces.to_vec(), false),
        (there, mirrored, back, true),
    ];
    ways.map(|(frame, profile, pieces, back)| {
        let m = sweep(
            &region(&[polygon(&profile)]),
            &frame,
            &path(&pieces),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap_or_else(|e| panic!("back {back}: {e:?}"));
        full_clean(&m.body);
        let mut f = m.faces;
        if back {
            f.walls.reverse();
            core::mem::swap(&mut f.start, &mut f.end);
        }
        assert!(f.corners.is_empty(), "{:?}", f.corners);
        let walls = f.walls.iter().flatten().flatten().flat_map(Wall::faces);
        let named: BTreeSet<FaceId> = walls.chain(f.start.iter().chain(&f.end).copied()).collect();
        let held: BTreeSet<FaceId> = m.body.faces().map(scx_brep::Face::id).collect();
        assert_eq!(named, held, "back {back}: the faces named, and the body's");
        (m.body, f)
    })
}

/// From where to where each of `faces` runs along the x, y and z axes, by its vertices, sorted.
fn runs_of(b: &Brep, faces: &[FaceId]) -> Vec<[[f64; 2]; 3]> {
    let mut runs: Vec<[[f64; 2]; 3]> = faces
        .iter()
        .map(|&f| {
            let mut run = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
            for u in b.face(f).unwrap().uses() {
                let p = u.start().point();
                for (r, c) in run.iter_mut().zip([p.x, p.y, p.z]) {
                    *r = [r[0].min(c), r[1].max(c)];
                }
            }
            run
        })
        .collect();
    runs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    runs
}

#[track_caller]
fn assert_runs(b: &Brep, faces: &[FaceId], want: &[[[f64; 2]; 3]], what: &str) {
    let got = runs_of(b, faces);
    let same = |(g, w): (&f64, &f64)| (g - w).abs() <= 1e-9;
    assert!(
        got.len() == want.len()
            && (got.iter().flatten().flatten())
                .zip(want.iter().flatten().flatten())
                .all(same),
        "{what}: {got:?}, want {want:?}"
    );
}

/// A wall that another leg of the path runs through names every face left of it, and one no leg
/// parts its one face. The last leg of [`hook`], 1 to each side of its line, crosses the first
/// between heights 4 and 6: the first leg's walls `x = -1` and `x = 1` are left below and above
/// it, and its own walls `z = 4` and `z = 6` on both sides of the first leg.
#[test]
fn a_wall_another_leg_runs_through_names_every_face_left() {
    let bar = [[-1.0, -0.5], [1.0, -0.5], [1.0, 0.5], [-1.0, 0.5]];
    let y = [-0.5, 0.5];
    for (b, f) in both_ways(&bar, &hook(10.0, 5.0, 10.0)) {
        assert_eq!(b.faces().len(), 14);
        for (segment, x) in [(1, 1.0), (3, -1.0)] {
            let [first, last] = [0, 2].map(|piece| &f.walls[piece][0][segment]);
            assert!(matches!(first, Wall::Split { .. }), "{first:?}");
            assert!(matches!(last, Wall::Split { .. }), "{last:?}");
            let below_and_above = [[[x, x], y, [0.0, 4.0]], [[x, x], y, [6.0, 10.0]]];
            assert_runs(&b, &first.faces(), &below_and_above, "the first leg");
            let z = 5.0 + x;
            let either_side = [[[-5.0, -1.0], y, [z, z]], [[1.0, 5.0], y, [z, z]]];
            assert_runs(&b, &last.faces(), &either_side, "the last leg");
        }
        // the flat sides are one face each along the whole path
        for segment in [0, 2] {
            let flat = &f.walls[0][0][segment];
            assert!(matches!(flat, Wall::Face(_)), "{flat:?}");
            assert!(f.walls.iter().all(|w| w[0][segment] == *flat));
        }
        assert_eq!((f.start.len(), f.end.len()), (1, 1));
    }
}

/// A cap that another leg runs over in the middle names both faces left of it. The last leg's
/// stem, 1 wide, covers the middle of the first leg's cap, a T whose bar is 4 long.
#[test]
fn a_cap_another_leg_runs_over_names_every_face_left() {
    let tee = [
        [-1.0, -0.5],
        [0.0, -0.5],
        [0.0, -2.0],
        [1.0, -2.0],
        [1.0, 2.0],
        [0.0, 2.0],
        [0.0, 0.5],
        [-1.0, 0.5],
    ];
    // by Pappus the area 5 along the legs, and round the bend its moment about the bend's axis,
    // `5 * 5 - 1.5`; less what the legs share: 3 by the stem, 3 by the bar's two arms
    let want = 5.0 * 15.5 + 1.5 * PI * 23.5 - 6.0;
    for (b, f) in both_ways(&tee, &hook(5.5, 5.0, 10.0)) {
        let m = measure_to(&b, 1e-10).unwrap();
        assert_within(m.volume, m.error.volume, want, "volume");
        let left = [[-2.0, -0.5], [0.5, 2.0]].map(|y| [[0.0, 1.0], y, [0.0, 0.0]]);
        assert_runs(&b, &f.start, &left, "the cap");
        assert_eq!(f.end.len(), 1);
    }
}

/// A wall whose last piece the union takes into another face goes by that face: it isn't lost. The
/// last leg covers the lower end of the first leg's wall `y = 1`, and what is left of that wall lies
/// in one plane with the bend's, one face with it. Its volume by Pappus as a plain bar's of the
/// same path, which has no such wall: the area along the legs and round the bend, less what the two
/// legs share.
#[test]
fn a_wall_left_in_the_face_beside_it_is_not_lost() {
    let bend = |start: Point3| Piece::Arc {
        centre: p3(5.0, 0.0, 5.5),
        axis: unit(0.0, 1.0, 0.0),
        start,
        angle: 0.75 * PI,
    };
    let r = 5.0 * core::f64::consts::FRAC_1_SQRT_2;
    let pieces = [
        line(Point3::ORIGIN, p3(0.0, 0.0, 5.5)),
        bend(p3(0.0, 0.0, 5.5)),
        bend(p3(5.0 + r, 0.0, 5.5 + r)),
        line(p3(5.0, 0.0, 0.5), p3(-5.0, 0.0, 0.5)),
    ];
    let bar = [[-1.0, 0.0], [1.0, 0.0], [1.0, 2.0], [-1.0, 2.0]];
    let stepped = [
        [-1.0, 0.0],
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [0.0, 2.0],
        [-1.0, 2.0],
    ];
    // the areas 3 and 4, their centroids 1/6 and 0 off the path away from the bend's axis
    let cases = [
        (
            &stepped[..],
            3.0 * (15.5 + 1.5 * PI * (5.0 + 1.0 / 6.0)) - 3.5,
        ),
        (&bar[..], 4.0 * (15.5 + 1.5 * PI * 5.0) - 6.0),
    ];
    for (profile, want) in cases {
        for (b, f) in both_ways(profile, &pieces) {
            let m = measure_to(&b, 1e-10).unwrap();
            assert_within(m.volume, m.error.volume, want, "volume");
            // the last leg lies over the whole cap
            assert_eq!((f.start.len(), f.end.len()), (0, 1), "{f:?}");
            if profile.len() == 6 {
                let beside = &f.walls[0][0][2];
                assert!(matches!(beside, Wall::Face(_)), "{beside:?}");
                assert_eq!(f.walls[1][0][2], *beside);
            }
        }
    }
}

/// Two arcs of radius `rho` and half of `angle` each about `(x, 0, z)`, from `start` (its `x` and
/// `z`) turning about `+y`, and the point they end at.
fn bend_in_two([x, z]: [f64; 2], rho: f64, start: [f64; 2], angle: f64) -> ([Piece; 2], Point3) {
    let arc = |start: Point3| Piece::Arc {
        centre: p3(x, 0.0, z),
        axis: unit(0.0, 1.0, 0.0),
        start,
        angle: 0.5 * angle,
    };
    let place = |turned: f64| {
        let from = fmath::atan2(start[1] - z, start[0] - x);
        let (s, c) = fmath::sin_cos(from - turned);
        p3(x + rho * c, 0.0, z + rho * s)
    };
    let pieces = [arc(p3(start[0], 0.0, start[1])), arc(place(0.5 * angle))];
    (pieces, place(angle))
}

/// A path that comes back through itself and bends so tightly that the section reaches past the
/// bend's axis is swept in stretches and united: a wall one stretch parts names both its faces,
/// where the path comes back in another stretch than the one it parts. The bar is 1 high, so its
/// volume is the area its strip covers in the path's plane, worked out by scanlines.
#[test]
fn a_wall_parted_past_a_tight_bend_names_every_face_left() {
    let bar = [[-1.0, -0.5], [1.0, -0.5], [1.0, 0.5], [-1.0, 0.5]];
    let (turn, over) = bend_in_two([0.5, 20.0], 0.5, [0.0, 20.0], FRAC_PI_2);
    let far = p3(6.5, 0.0, 20.5);
    let round = Piece::Arc {
        centre: p3(6.5, 0.0, 15.5),
        axis: unit(0.0, 1.0, 0.0),
        start: far,
        angle: PI,
    };
    let pieces = [
        line(Point3::ORIGIN, p3(0.0, 0.0, 20.0)),
        turn[0],
        turn[1],
        line(over, far),
        round,
        line(p3(6.5, 0.0, 10.5), p3(-5.5, 0.0, 10.5)),
    ];
    for (b, f) in both_ways(&bar, &pieces) {
        let m = measure_to(&b, 1e-10).unwrap();
        assert!((m.volume - 104.933_072).abs() < 2e-6, "{}", m.volume);
        for (piece, segment) in [(0, 1), (0, 3), (5, 1), (5, 3)] {
            let wall = &f.walls[piece][0][segment];
            assert!(matches!(wall, Wall::Split { .. }), "{piece}: {wall:?}");
        }
    }
}

/// A wall in two faces, one of which a later stretch covers whole, is the other one and isn't
/// lost: a hook whose last leg parts its first, then a tight bend and a leg back over what stands
/// above the crossing. Its volume as in the test before.
#[test]
fn a_parted_wall_a_later_stretch_covers_half_of_is_not_lost() {
    let bar = [[-1.0, -0.5], [1.0, -0.5], [1.0, 0.5], [-1.0, 0.5]];
    let slope: f64 = 0.18;
    let lean = fmath::atan2(slope, 1.0);
    let (turn, on) = bend_in_two([-4.0, 2.5], 0.5, [-4.0, 2.0], PI - lean);
    let mut pieces = vec![
        line(Point3::ORIGIN, p3(0.0, 0.0, 4.4)),
        Piece::Arc {
            centre: p3(2.4, 0.0, 4.4),
            axis: unit(0.0, 1.0, 0.0),
            start: p3(0.0, 0.0, 4.4),
            angle: 1.5 * PI,
        },
        line(p3(2.4, 0.0, 2.0), p3(-4.0, 0.0, 2.0)),
    ];
    pieces.extend(turn);
    pieces.push(line(on, p3(2.2, 0.0, on.z + slope * (2.2 - on.x))));
    for (b, _) in both_ways(&bar, &pieces) {
        let m = measure_to(&b, 1e-10).unwrap();
        assert!((m.volume - 50.026_065).abs() < 2e-6, "{}", m.volume);
    }
}

/// Fuzz-derived (PF4127, the near-U-turn family): a rectangle square to a path in the `xy`
/// plane (a lead up `+y` to the origin, an arc about `-z` round `[r, 0, 0]`, a tail along
/// its end's tangent) that turns past half a turn and comes back through what it swept. Each
/// built Full-unclean (`FacesCross`) on main and builds Full clean now, short of the pin's
/// plain sum (the overlap removed) and at the swept set's volume sampled independently
/// (6.4M jittered grid points tested against every section in closed form; `want` and its
/// standard error from that sampler, held to four of them).
#[test]
fn near_u_turns_that_come_back_through_their_own_tube_sweep_the_swept_set() {
    // (r, w, h, (ox, oy), lead, angle, tail, sampled volume, its standard error)
    let cases = [
        (
            5.402,
            8.915,
            5.878,
            (-2.603, 0.974),
            9.653,
            5.345,
            0.0,
            2698.9434,
            3.1491,
        ),
        (
            6.000,
            6.809,
            6.377,
            (0.044, -3.189),
            0.0,
            5.725,
            2.674,
            1590.7438,
            1.8872,
        ),
        (
            8.237,
            2.839,
            6.013,
            (5.571, 3.721),
            4.190,
            5.389,
            4.367,
            331.0270,
            1.4400,
        ),
    ];
    for (r, w, h, (ox, oy), lead, angle, tail, sampled, se) in cases {
        let mut pieces = Vec::new();
        if lead > 0.0 {
            pieces.push(line(p3(0.0, -lead, 0.0), Point3::ORIGIN));
        }
        pieces.push(Piece::Arc {
            centre: p3(r, 0.0, 0.0),
            axis: unit(0.0, 0.0, -1.0),
            start: Point3::ORIGIN,
            angle,
        });
        if tail > 0.0 {
            let (s, c) = fmath::sin_cos(angle);
            let end = p3(r - r * c, r * s, 0.0);
            pieces.push(line(end, end + Vec3::new(s, c, 0.0) * tail));
        }
        let frame = Frame::new(p3(0.0, -lead, 0.0), Vec3::Y, Vec3::X).unwrap();
        let rect = polygon(&[
            [ox - w / 2.0, oy - h / 2.0],
            [ox + w / 2.0, oy - h / 2.0],
            [ox + w / 2.0, oy + h / 2.0],
            [ox - w / 2.0, oy + h / 2.0],
        ]);
        let b = sweep(
            &region(&[rect]),
            &frame,
            &path(&pieces),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        full_clean(&b);
        let v = measure(&b).volume;
        let pappus = w * h * (lead + tail + angle * (r - ox));
        assert!(v < pappus * (1.0 - 1e-6), "{v} vs the plain sum {pappus}");
        assert!(
            (v - sampled).abs() <= 4.0 * se,
            "{v} vs sampled {sampled} +- {se}"
        );
    }
}

/// Fuzz-derived (PF4127, a path in space, review grid seed 6 case 180): a rectangle square to
/// two arcs in different planes and a short tail, turning 5.33 in all, whose sections never
/// meet: the tail's sections (its last arc turns 1.26) lean far to the bend's outside, but the
/// path does not come back through what it swept. The guard reads the pairs across the
/// second arc by the sections' points and leaves out those along a stretch turning at most
/// half a turn (`clear`, "Sections across", "Runs on"; neither alone parts them), and the
/// path sweeps in one piece. Before, the guard read the sections by their reach, and the halves'
/// union refused the grid's case (`EndsJoin`, an SSI pair of the walls' cones) where main
/// built it. The volume is the swept set's, sampled independently (a 500-per-side jittered
/// grid tested against every section in closed form; held to four standard errors). The Full
/// check leaves 4 pairs undecided (SSI between the arcs' walls, as on main), so the test
/// reads the findings list, the class and the volume.
#[test]
fn a_space_path_whose_tail_leans_outside_its_bend_sweeps_in_one_piece() {
    // each arc: (radius, angle, roll of its centre about the tangent from the carried normal)
    let arcs = [(9.38, 4.078, 6.128), (9.02, 1.256, 0.684)];
    let (ox, oy, w, h, tail) = (-3.745, 1.578, 8.727, 5.216, 0.536);
    let turn = |v: Vec3, a: Vec3, angle: f64| {
        let (s, c) = fmath::sin_cos(angle);
        v * c + a.cross(v) * s + a * (a.dot(v) * (1.0 - c))
    };
    let (mut at, mut t, mut n) = (Point3::ORIGIN, Vec3::Z, Vec3::X);
    let mut pieces = Vec::new();
    for (r, angle, roll) in arcs {
        let (s, c) = fmath::sin_cos(roll);
        let towards = n * c + t.cross(n) * s;
        let centre = at + towards * r;
        let axis = t.cross(towards).normalized().unwrap();
        pieces.push(Piece::Arc {
            centre,
            axis,
            start: at,
            angle,
        });
        at = centre + turn(at - centre, axis.as_vec(), angle);
        t = turn(t, axis.as_vec(), angle);
        n = turn(n, axis.as_vec(), angle);
    }
    pieces.push(line(at, at + t * tail));
    let rect = polygon(&[
        [ox - w / 2.0, oy - h / 2.0],
        [ox + w / 2.0, oy - h / 2.0],
        [ox + w / 2.0, oy + h / 2.0],
        [ox - w / 2.0, oy + h / 2.0],
    ]);
    let (b, _) = make(&[rect], &pieces);
    let r = scx_check::check(&b, &mut PlainCx::new().cx(&doc()), scx_check::Scope::Full).unwrap();
    assert!(r.list.is_empty(), "{r:?}");
    assert_eq!(r.class, scx_check::Class::Solid);
    let (sampled, se) = (3122.3436, 0.8914);
    let v = measure(&b).volume;
    assert!(
        (v - sampled).abs() <= 4.0 * se,
        "{v} vs sampled {sampled} +- {se}"
    );
}

/// PF4111: a bar wholly to one side of the D on legs 1 and 6 (the semicircle of radius 2 on
/// legs, closed by its base, two square corners). Forward the path goes round clockwise seen
/// from `+y`, so `+x` of the section is the inside; back, the outside. Under the PF3469 rule
/// (Brett 12-13: a sharp corner is mitre-trimmed) the bar `[a, b]` inside is the ring between
/// the D inset by `a` and by `b`, `A(-a) - A(-b)`, and outside the ring between the D grown
/// by `a` and by `b`, `A(a) - A(b)` with `A(d) = (4 + 2 d)(legs + d) + pi (2 + d)^2 / 2`
/// (the grown D keeps square corners, the inset one too). The same body either way round:
/// the bar `[a, b]` forward is `[-b, -a]` back. sr3's census called the inside rings short
/// against its union of placements, which fills the inner corner's two squares,
/// `2 (2 a (b - a) + a^2)`, and was not moved to the mitre (PF4111). The pin builds the same
/// rings (22ba5d37ce: legs 1 `[0.15, 0.5]` inside 3.486759, outside 5.111471).
#[test]
fn a_bar_to_one_side_of_the_d_on_legs_is_the_mitred_ring_either_way_round() {
    let ring = |legs: f64, a: f64, b: f64| {
        let area = |d: f64| (4.0 + 2.0 * d) * (legs + d) + 0.5 * PI * (2.0 + d) * (2.0 + d);
        (area(b) - area(a)).abs()
    };
    // (legs 1 inside from a bar reaching the legs length, the bases mitres meet: PF4361)
    for (legs, bars) in [
        (1.0, &[(0.15, 0.5)][..]),
        (6.0, &[(0.15, 0.5), (0.3, 1.0), (0.45, 1.5)][..]),
    ] {
        let d = d_with_legs(legs, &[]);
        for &(a, b) in bars {
            let inside = ring(legs, -a, -b);
            let outside = ring(legs, a, b);
            for (way, pieces, lo, hi, want) in [
                ("forward, inside", d.clone(), a, b, inside),
                ("forward, outside", d.clone(), -b, -a, outside),
                ("back, inside", reversed(&d), -b, -a, inside),
                ("back, outside", reversed(&d), a, b, outside),
            ] {
                let what = format!("legs {legs}, bar [{lo}, {hi}], {way}");
                let m = sweep(
                    &region(&[polygon(&[[lo, 0.0], [hi, 0.0], [hi, 1.0], [lo, 1.0]])]),
                    &at_start(&pieces),
                    &path(&pieces),
                    &PLAIN,
                    &mut PlainCx::new().cx(&doc()),
                )
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                assert_volume(&m.body, want, &what);
                assert!(
                    m.faces.warnings.is_empty(),
                    "{what}: {:?}",
                    m.faces.warnings
                );
                let bad = violations(&m.body.edit(), Tolerance::default());
                assert!(bad.is_empty(), "{what}: {bad:?}");
            }
        }
    }
}

/// PF4089: a tip past a lone bend's axis wider than the zone (`e` 1.7e-5 to 2.2e-5 past it
/// with its edges `atan(1 / 2)` off the axis's normal, `w` 3: the tip `e` across where it
/// crosses the axis, inscribed circle 0.62 `e`; `e` 5e-5 with `w` 1, 1e-4 with `w` 0.5).
/// Main refused these `BendCut(Undecided)`: the stretch of the axis inside the tip has its
/// middle within the zone of the tip's sides and its ends on them. The cut decides it at the
/// pin's band, 1e-7 (SolidCraft's `halves_across`): the tip is turned on its own, and the
/// body is the truth, Full and testkit clean, nothing of the tip removed. The tip's two sides rise
/// by `w e / l`, under the zone, so each turns on the plane at its middle height and records it
/// (`PF7446`): one record and one warning each, of the `theta e^2 h / 12` it moves (1e-15 mm3 here)
/// and at most three times that; a rise over the zone (`e` 2.2e-5) turns its cone and records
/// nothing. The pin builds the `w` 3
/// tips a quarter turn and `3 pi / 4` in the plain frame (exactly for `e` 2e-5 and 2.2e-5,
/// 4e-5 short at 1.7e-5) and refuses the rest. Not here: `e` 2e-5 in a frame turned 0.7 rad
/// about (1, 2, 3) (`Defect(Pcurve(NeedsFit))`; the pin refuses it, status 1025), and a quarter
/// turn of it moved off the origin too (built, testkit `UvGap`, as main builds `e` 2.5e-5 there;
/// the pin refuses it, status 1001).
#[test]
fn a_tip_past_a_lone_bends_axis_wider_than_the_zone_is_turned_whole() {
    let (rho, l) = (2.0, 6.0);
    let mut cases = Vec::new();
    for theta in [FRAC_PI_2, 1.0, 0.75 * PI] {
        for e in [1.7e-5, 2e-5, 2.2e-5] {
            cases.push((theta, e, 3.0));
        }
        cases.push((theta, 5e-5, 1.0));
        cases.push((theta, 1e-4, 0.5));
    }
    for (k, frame) in plain_and_far().iter().enumerate() {
        for &(theta, e, w) in &cases {
            let a = rho + e;
            let p = [
                [a - l, -w],
                [a, 0.0],
                [a - l, w],
                [a - l - 4.0, w],
                [a - l - 4.0, -w],
            ];
            let what = format!("frame {k} theta {theta} e {e:e} w {w}");
            let m = lone_in(frame, &[polygon(&p)], rho, theta)
                .unwrap_or_else(|x| panic!("{what}: {x:?}"));
            assert_full(&m.body, &what);
            let bad = violations(&m.body.edit(), Tolerance::default());
            assert!(bad.is_empty(), "{what}: {bad:?}");
            assert_warned_per_record(&m.body, &m.faces.warnings, &what);
            let truth = pappus(&p, rho, theta);
            let mass = measure_to(&m.body, 1e-13).unwrap();
            let rise = w * e / l;
            let records = m.body.removed().len();
            // (at `e` 2e-5 the rise is the zone itself, on the side its rounding puts it)
            if (rise - 1e-5).abs() > 1e-12 {
                assert_eq!(records, if rise < 1e-5 { 2 } else { 0 }, "{what}");
            }
            let moved = records as f64 * theta * e * e * rise / 12.0;
            assert!(
                moved <= mass.removed && mass.removed <= 3.03 * moved,
                "{what}: {moved:e}, {:?}",
                m.body.removed()
            );
            let off = (mass.volume - truth).abs();
            assert!(off <= mass.error.volume + 1e-10, "{what}: off {off:e}");
        }
    }
}

/// PF4409: a tip past a lone bend's axis whose crossings of it are the zone apart (`w` 1,
/// `l` 6, `e` 3e-5: half-width `w e / l` 5e-6 there; `w` 0.5 at 6e-5) or a little more (`e`
/// 3.02e-5 and 3.04e-5, under `zone / cos(atan(w / l))` apart). The tip is gone (PF3488), the
/// near side cut along the axis between the crossings; but that stretch's far end lies within
/// the zone of the tip edge before it, so the cut runs that edge on to it (since PF4453 by
/// itself: the trace joins lines only within the pin's half degree) and the near side's corner
/// moves onto it, the sliver between (`2 w e / l` wide at the axis, `w e l turn
/// / 3` of volume) gone with it. Main recorded only the tip (`Opened`, about 7e-15) and was
/// 9.4e-5 (quarter turn), 6.0e-5 (1 rad) and 1.4e-4 (`3 pi / 4`) short of the truth at 3e-5
/// in the plain and far frames: the record false. The sliver is now recorded too
/// (`Collapsed`, warned) and the body lies within the records' bound of the truth in every
/// frame (where rounding puts the crossings under the zone apart the cut reads them as one
/// place, `Collapsed` alone, as main did). At `e` 3.05e-5 the stretch stands clear of the
/// edge: the tip alone, the body the near side exactly. The pin refuses all of these ("an
/// edge not read exactly in the plane").
#[test]
fn a_tip_whose_crossings_are_the_zone_apart_stays_within_its_records_bound() {
    use scx_brep::op::Removal;
    let (rho, l) = (2.0, 6.0);
    // (half-width, reach past the axis, whether the stretch stands clear of the edge)
    let cases = [
        (1.0, 3e-5, false),
        (1.0, 3.02e-5, false),
        (1.0, 3.04e-5, false),
        (1.0, 3.05e-5, true),
        (0.5, 6e-5, false),
    ];
    for (k, frame) in four_frames().iter().enumerate() {
        for theta in [FRAC_PI_2, 1.0, 0.75 * PI] {
            for &(w, e, clear) in &cases {
                let a = rho + e;
                let drawn = [
                    [a - l, -w],
                    [a, 0.0],
                    [a - l, w],
                    [a - l - 4.0, w],
                    [a - l - 4.0, -w],
                ];
                // the loop either way round: the cut traces the near side counterclockwise,
                // so the corner it passes over is the one at the other crossing
                let mut back = drawn;
                back.reverse();
                for (way, p) in [("as drawn", drawn), ("reversed", back)] {
                    let what = format!("frame {k} theta {theta} w {w} e {e:e} {way}");
                    let m = lone_in(frame, &[polygon(&p)], rho, theta)
                        .unwrap_or_else(|x| panic!("{what}: {x:?}"));
                    assert_full(&m.body, &what);
                    let bad = violations(&m.body.edit(), Tolerance::default());
                    assert!(bad.is_empty(), "{what}: {bad:?}");
                    let removed = m.body.removed();
                    assert!(!removed.is_empty(), "{what}: no record");
                    assert!(
                        removed
                            .iter()
                            .all(|r| matches!(r.how, Removal::Opened | Removal::Collapsed)),
                        "{what}: {removed:?}"
                    );
                    assert_warned_per_record(&m.body, &m.faces.warnings, &what);
                    let truth = pappus(&p, rho, theta).abs();
                    let bound: f64 = removed.iter().map(|r| r.bound).sum();
                    let mass = measure_to(&m.body, 1e-13).unwrap();
                    let off = (mass.volume - truth).abs();
                    assert!(
                        off <= bound + mass.error.volume,
                        "{what}: volume {} vs truth {truth} (off {off:e}, bound {bound:e})",
                        mass.volume
                    );
                    // the corner the cut passes over is always recorded
                    assert!(
                        clear || removed.iter().any(|r| r.how == Removal::Collapsed),
                        "{what}: {removed:?}"
                    );
                    if clear {
                        // clear of the edge: the tip alone, the near side exactly
                        assert_eq!(removed.len(), 1, "{what}: {removed:?}");
                        let y = w * e / l;
                        let mut near = drawn.to_vec();
                        near.splice(1..2, [[rho, -y], [rho, y]]);
                        let off = (mass.volume - pappus(&near, rho, theta)).abs();
                        assert!(off <= mass.error.volume + 1e-10, "{what}: off {off:e}");
                    }
                }
            }
        }
    }
}

/// PF4794 (the pin's `smlib_sweeps::halves_across`): a lone bend whose axis cuts the profile's
/// one arc so that the side past the axis holds two pieces of it, either side of a V notch.
/// The cut keeps every piece, each a face named by the arc: the arc's wall is
/// [`Wall::Pieces`], the near side's face first, then the far side's two; the notch's lines
/// each name their one face. The pin builds 9 faces at both turns (probe on the same input),
/// as here. The sides meet only along the axis (turned under a half turn), so the volume is
/// Pappus over each side about the axis: `angle * integral |x - big| dA` over the disc less the
/// segment past the notch's chord and the notch's triangle, in closed form (the pin's volume
/// agrees to 1e-15).
#[test]
fn an_arc_cut_twice_past_a_lone_bend_s_axis_names_each_piece() {
    let (big, r, e, th, tip) = (2.0, 1.0, 0.5, PI / 6.0, 2.2);
    let cx = big - r + e;
    let (s, c) = (fmath::sin(th), fmath::cos(th));
    let a0 = [cx + r * c, r * s];
    let a1 = [cx + r * c, -r * s];
    // a segment of the circle past `u = h` from its centre: area and first moment about the
    // centre's line `u = 0`
    let seg = |h: f64| {
        let q = r * r - h * h;
        (
            r * r * fmath::acos(h / r) - h * q.sqrt(),
            2.0 / 3.0 * q * q.sqrt(),
        )
    };
    let h = big - cx;
    let (a, m) = seg(h);
    let disc = h * PI * r * r + 2.0 * (m - h * a);
    let (a2, m2) = seg(r * c);
    let cap = m2 + (cx - big) * a2;
    let x0 = cx + r * c;
    let tri = r * s * (x0 - tip) * ((2.0 * x0 + tip) / 3.0 - big);
    for angle in [1.0, 2.4] {
        let what = format!("notch past a lone bend of {angle}");
        let made = sweep(
            &region(&[vec![
                arc([cx, 0.0], a0, a1, true),
                ln(a1, [tip, 0.0]),
                ln([tip, 0.0], a0),
            ]]),
            &plain(),
            &path(&[Piece::Arc {
                centre: p3(big, 0.0, 0.0),
                axis: unit(0.0, 1.0, 0.0),
                start: Point3::ORIGIN,
                angle,
            }]),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap_or_else(|x| panic!("{what}: {x:?}"));
        assert_full(&made.body, &what);
        assert_eq!(made.body.faces().count(), 9, "{what}: the pin's face count");
        let walls = &made.faces.walls[0][0];
        let Wall::Pieces(arcs) = &walls[0] else {
            panic!("{what}: {walls:?}");
        };
        assert_eq!(arcs.len(), 3, "{what}: {walls:?}");
        for f in arcs {
            assert!(made.body.face(*f).is_some(), "{what}: {f:?}");
        }
        assert!(
            matches!(walls[1..], [Wall::Face(_), Wall::Face(_)]),
            "{what}: {walls:?}"
        );
        let v = measure_to(&made.body, 1e-13).unwrap().volume;
        let want = angle * (disc - cap - tri);
        assert!((v - want).abs() <= 1e-9 * want, "{what}: {v} vs {want}");
    }
}

/// PF5163, one law for a bend capped at one end: its vertex turns in place wherever the step
/// it collapses, at most `e` times the chord of the turn, is under the zone, with no cap at
/// the pin's band for the radius (`walls::band`). Turning 0.2 rad at radius 2 that reach is
/// `zone / (2 sin 0.1)`, 5.0e-5, against the pin's band 1.41e-5: the square reaching 2e-5 to
/// 4.5e-5 past or short of the axis, both orders, turns its vertex in place, recorded and
/// warned, Full and testkit clean within the records' bound of the truth. Before, these
/// refused (`Turn` past the axis, `ShortPiece` short of it: the true route's side past the
/// axis turns, and its inner wall's edge is, under the zone); the pin refuses them too
/// ("not a closed solid" past, status 1006 short). From 6e-5 on, either side, the true route
/// builds the truth with nothing removed, as on main and the pin (381.600432 at -6e-5).
#[test]
fn a_bend_capped_at_one_end_turns_in_place_wherever_the_step_is_under_the_zone() {
    for bend_first in [true, false] {
        for e in [2e-5, 3e-5, 4.5e-5, -2e-5, -3e-5, -4.5e-5] {
            let what = format!("theta 0.2, bend first {bend_first}, e = {e:e}");
            let (made, truth) = capped_square(e, 0.2, bend_first);
            let m = made.unwrap_or_else(|err| panic!("{what}: {err:?}"));
            assert_recorded(
                &m.body,
                &m.faces,
                truth,
                scx_brep::op::Removal::Collapsed,
                &what,
            );
        }
        for e in [6e-5, -6e-5] {
            let what = format!("theta 0.2, bend first {bend_first}, e = {e:e}");
            let (made, truth) = capped_square(e, 0.2, bend_first);
            let m = made.unwrap_or_else(|err| panic!("{what}: {err:?}"));
            assert_full(&m.body, &what);
            let bad = violations(&m.body.edit(), Tolerance::default());
            assert!(bad.is_empty(), "{what}: {bad:?}");
            assert!(
                m.body.removed().is_empty(),
                "{what}: {:?}",
                m.body.removed()
            );
            let mass = measure_to(&m.body, 1e-13).unwrap();
            assert!(
                (mass.volume - truth).abs() <= 1e-9,
                "{what}: volume {} vs {truth}",
                mass.volume
            );
        }
    }
}

/// `section` swept along two legs, `legs` long, and the bend of `radius` turning `theta` between
/// them, toward the section's `+x`; its axis lies at `x = radius`.
fn bend_between_legs(
    section: &Region,
    radius: f64,
    theta: f64,
    legs: [f64; 2],
) -> Result<scx_make::Made<SweepFaces>, MakeError> {
    bend_between_legs_at(section, radius, theta, legs, 0.0)
}

/// [`bend_between_legs`] with the path starting `x` along the x axis; a negative `radius` turns
/// the bend toward `-x`, its axis at `x = radius` in the section.
fn bend_between_legs_at(
    section: &Region,
    radius: f64,
    theta: f64,
    legs: [f64; 2],
    x: f64,
) -> Result<scx_make::Made<SweepFaces>, MakeError> {
    let (s, c) = fmath::sin_cos(theta);
    let way = radius.signum();
    let foot = p3(x, 0.0, legs[0]);
    let end = p3(x + radius - radius * c, 0.0, legs[0] + radius.abs() * s);
    let pieces = [
        line(p3(x, 0.0, 0.0), foot),
        Piece::Arc {
            centre: p3(x + radius, 0.0, legs[0]),
            axis: unit(0.0, way, 0.0),
            start: foot,
            angle: theta,
        },
        line(end, p3(end.x + way * legs[1] * s, 0.0, end.z + legs[1] * c)),
    ];
    let start = plain();
    let start = Frame::new(p3(x, 0.0, 0.0), start.z().as_vec(), start.x().as_vec()).unwrap();
    sweep(
        section,
        &start,
        &path(&pieces),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
}

/// The volume swept round a bend of `theta` with legs of `legs` in all: the section's area over
/// the legs, the sector of its part short of the axis (`near`, the integral of the distance to
/// the axis), and the legs' overlap past the axis taken once (`far`, the same integral there).
fn mitred_volume(area: f64, near: f64, far: f64, theta: f64, legs: f64) -> f64 {
    area * legs + theta * near - 2.0 * fmath::tan(0.5 * theta) * far
}

/// `made`, a mitred bend: Full and testkit clean, nothing left out, of volume `truth`; what is
/// wrong with it, if anything.
fn mitred_fault(
    made: Result<scx_make::Made<SweepFaces>, MakeError>,
    truth: f64,
    faces: usize,
) -> Option<String> {
    let m = match made {
        Ok(m) => m,
        Err(e) => return Some(format!("{e:?}")),
    };
    let full = scx_check::check(
        &m.body,
        &mut PlainCx::new().cx(&doc()),
        scx_check::Scope::Full,
    );
    let clean = full
        .as_ref()
        .is_ok_and(|f| f.list.is_empty() && f.undecided.is_empty());
    let bad = violations(&m.body.edit(), Tolerance::default());
    let volume = measure_to(&m.body, 1e-13).map(|v| v.volume);
    let right = volume.as_ref().is_ok_and(|v| (v - truth).abs() <= 1e-9);
    let n = m.body.faces().len();
    (!(clean && bad.is_empty() && right && n == faces && m.body.removed().is_empty())).then(|| {
        format!("clean {clean}, violations {bad:?}, volume {volume:?} vs {truth}, {n} faces")
    })
}

/// Row `PF5371`: a profile reaching `e` past the axis of a bend between two straight legs. The
/// legs cover what the bend sweeps past the axis, so they are mitred there: on the plane through
/// the axis that halves the turn, over `e tan(theta / 2)`. A square from 6 short of the axis, and
/// a pointed bar (rows `PF6903` and `PF6904`: a defect at a large radius, a cone not met at a
/// small one), over radius, turn and reach. Every body is the truth (`mitred_volume`), clean, of
/// the faces a user counts: the legs' and the bend's flat sides are one face each.
///
/// The same at every reach: within the resolution, 1e-5 mm, and within the band where the pin
/// turns the profile's edge in place. Only a pointed bar's tip is one vertex there, where its
/// cut sides are shorter than the resolution (3.2 `e`); it and what ends on it record how far
/// that vertex stands off them. The path starts at the origin and at x 2000.
#[test]
fn a_bends_legs_are_mitred_past_its_axis() {
    let reaches = [
        1e-9, 1e-7, 1e-6, 3e-6, 3.3e-6, 9e-6, 1e-5, 1.05e-5, 1.2e-5, 2e-5, 4.5e-5, 1e-4, 2e-4,
        4.5e-4, 1e-3, 1e-2, 0.1,
    ];
    let mut faults = Vec::new();
    for (radius, theta) in [
        (2.0, 0.05),
        (50.0, 0.05),
        (1000.0, 0.05),
        (2.0, 0.2),
        (1000.0, 0.2),
        (2.0, 1.0),
        (1000.0, 1.0),
        (2.0, 2.0),
    ] {
        for (e, x, way) in reaches
            .iter()
            .flat_map(|&e| [(e, 0.0, 1.0), (e, 2000.0, 1.0), (e, 0.0, -1.0)])
        {
            // the profile's points at these distances from the axis, past it above zero
            let at = |m: f64| way * (radius + m);
            let turned = |mut points: Vec<[f64; 2]>| {
                if way < 0.0 {
                    points.reverse();
                }
                region(&[polygon(&points)])
            };
            let square = turned(vec![
                [at(-6.0), -3.0],
                [at(e), -3.0],
                [at(e), 3.0],
                [at(-6.0), 3.0],
            ]);
            let pointed = turned(vec![
                [at(-6.0), -3.0],
                [at(-1.0), -3.0],
                [at(e), 0.0],
                [at(-1.0), 3.0],
                [at(-6.0), 3.0],
            ]);
            let w = 6.0 / (1.0 + e);
            for (name, section, area, near, far, faces) in [
                ("square", &square, 6.0 * (6.0 + e), 108.0, 3.0 * e * e, 9),
                (
                    "pointed",
                    &pointed,
                    33.0 + 3.0 * e,
                    105.0 + w * (0.5 * e + 1.0 / 3.0),
                    w * e * e * e / 6.0,
                    13,
                ),
            ] {
                let what = format!("{name}, radius {radius}, theta {theta}, e {e:e}, x {x}, {way}");
                let made = bend_between_legs_at(section, way * radius, theta, [10.0, 10.0], x);
                let truth = mitred_volume(area, near, far, theta, 20.0);
                // past the axis by no more than the resolution, each of the two flat sides is
                // three faces, as where the profile only touches the axis
                let faces = if e <= 1e-5 { faces + 4 } else { faces };
                if let Some(f) = mitred_fault(made, truth, faces) {
                    faults.push(format!("{what}: {f}"));
                }
            }
        }
    }
    assert!(
        faults.is_empty(),
        "{}:\n{}",
        faults.len(),
        faults.join("\n")
    );
}

/// What `body`'s records of reach on its uses, edges and vertices do not cover: for each use that
/// records one, how far the wall's points at the ends of its pcurve stand from the edge's own ends
/// and from the vertices there; and how many such uses there are.
fn records_short(body: &Brep) -> (Vec<String>, usize) {
    let (mut out, mut read) = (Vec::new(), 0);
    let uses = body
        .faces()
        .flat_map(|f| f.loops().flat_map(scx_brep::Loop::uses));
    for u in uses.collect::<Vec<_>>() {
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            continue;
        };
        let (own, edge) = (u.bound(), u.edge().accuracy());
        if own.is_none() && edge.is_none() {
            continue;
        }
        read += 1;
        let ends = [u.edge().start(), u.edge().end()];
        for (t, i) in [(interval.min(), 0), (interval.max(), 1)] {
            let lifted = u.face().surface().point(curve.point(t));
            let vertex = ends[i];
            let mut held = vec![
                ("use", own, vertex.point()),
                ("vertex", vertex.accuracy(), vertex.point()),
            ];
            if let EdgeShape::Curve { curve, interval } = u.edge().shape() {
                let at = curve.point(if i == 0 {
                    interval.min()
                } else {
                    interval.max()
                });
                held.extend([("use", own, at), ("edge", edge, at)]);
            }
            for (what, reach, p) in held {
                let Some(reach) = reach.map(|r| r.acc.length().mm()) else {
                    continue;
                };
                let off = p.distance(lifted);
                if off > reach {
                    out.push(format!(
                        "{what} {:?} records {reach:e}, stands {off:e} off",
                        u.edge().id()
                    ));
                }
            }
        }
    }
    (out, read)
}

/// Row `PF5371`: where a mitred bend makes a cut one vertex with the profile's own, the records on
/// that vertex, the edge to it and the edge's and the pole's use on the turned wall hold how far
/// the stored curves and the stored wall end from it. The wall is a cone rebuilt from its wide end
/// and its slope: along a profile 100001 tall its apex is found 1.5e-11 beside the cut's point on
/// the axis (the first case: 5.820838850923e-6 along it, where the line crosses at
/// 5.820824298669e-6), which the profile's distances from the path do not tell. The same turned
/// the other way, upside down, moved along x and up; and an arc's end, whose wall is a sphere or a
/// spindle torus's piece.
#[test]
fn a_mitred_bends_records_hold_a_tall_walls_own_apex() {
    let e = fmath::powi(2.0, -34);
    let tall = 100_001.0;
    let mut faults = Vec::new();
    let mut check = |what: &str, section: &Region, radius: f64, x: f64| match bend_between_legs_at(
        section,
        radius,
        1.0,
        [10.0, 10.0],
        x,
    ) {
        Err(e) => faults.push(format!("{what}: {e:?}")),
        Ok(m) => {
            let (short, read) = records_short(&m.body);
            if read == 0 {
                faults.push(format!("{what}: nothing recorded"));
            }
            faults.extend(short.iter().map(|s| format!("{what}: {s}")));
            let full = scx_check::check(
                &m.body,
                &mut PlainCx::new().cx(&doc()),
                scx_check::Scope::Full,
            );
            if !full.is_ok_and(|f| f.list.is_empty()) {
                faults.push(format!("{what}: not clean"));
            }
        }
    };
    for (way, up, y, x) in [
        (1.0, 1.0, 0.0, 0.0),
        (-1.0, 1.0, 0.0, 0.0),
        (1.0, -1.0, 0.0, 0.0),
        (1.0, 1.0, 0.0, 2000.0),
        (1.0, 1.0, 77_777.7, 0.0),
        (-1.0, -1.0, -33_333.3, 2000.0),
    ] {
        let mut points = [[-4.0, 0.0], [2.0 + e, 0.0], [1.0, tall], [-4.0, tall]]
            .map(|[a, b]| [way * a, up * b + y]);
        if way * up < 0.0 {
            points.reverse();
        }
        let what = format!("line, {way} {up}, {y} up, x {x}");
        check(&what, &region(&[polygon(&points)]), way * 2.0, x);
    }
    // an arc of radius 3 from 2e-6 past the axis, about a centre on it and 1 short of it
    for (centre, y) in [(2.0, 0.0), (1.0, 0.0), (2.0, tall), (1.0, tall)] {
        let from = Point2::new(
            2.0 + 2e-6,
            y + f64::sqrt(9.0 - fmath::powi(2.0 + 2e-6 - centre, 2)),
        );
        let to = Point2::new(centre - 3.0, y);
        let foot = Point2::new(centre - 3.0, y - 5.0);
        let below = Point2::new(2.0 + 2e-6, y - 5.0);
        let section = Region::new(
            vec![
                Segment::arc(Point2::new(centre, y), from, to, Sense::Forward),
                Segment::line(to, foot),
                Segment::line(foot, below),
                Segment::line(below, from),
            ],
            Vec::new(),
            doc().resolution(),
        )
        .unwrap();
        check(&format!("arc about {centre}, {y} up"), &section, 2.0, 0.0);
    }
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

/// Row `PF5371`: over a turn of more than a quarter each leg's strip past the axis runs on into the
/// other leg short of the axis, by up to `-e cos T`. A hole there is filled by it, and a bar thinner
/// than that has it stand out of its near side: the swept solid holds two such wedges more than
/// the legs met on their mitre, `e^2 tan(T - pi / 2) / 2` each by unit height where the strip crosses
/// the whole hole. The pin's volume is the same (its `sweep` of the hole 5e-6 short of the axis,
/// 0.2288 over the mitre's). A hole farther short is clear of the strip.
#[test]
fn a_leg_running_into_the_other_legs_hole_past_a_quarter_turn_fills_it() {
    let (radius, theta, e) = (2.0, 2.0, 0.5);
    let bar = |near: f64| {
        polygon(&[
            [radius - near, -3.0],
            [radius + e, -3.0],
            [radius + e, 3.0],
            [radius - near, 3.0],
        ])
    };
    for short in [1.0, 0.3, 1e-3] {
        let hole = polygon(&[
            [radius - 3.0, -1.0],
            [radius - 3.0, 1.0],
            [radius - short, 1.0],
            [radius - short, -1.0],
        ]);
        let m = bend_between_legs(&region(&[bar(6.0), hole]), radius, theta, [10.0, 10.0]).unwrap();
        let area = 6.0 * (6.0 + e) - 2.0 * (3.0 - short);
        let near = 108.0 - (9.0 - short * short);
        let mitred = mitred_volume(area, near, 3.0 * e * e, theta, 20.0);
        // the strip of one leg, `x` past the axis at depth `d` along it, is `x cos T + d sin T`
        // past it for the other: in the hole from `short` short of the axis on
        let wedge = strip_in_hole(e, theta, short);
        let truth = mitred + 2.0 * 2.0 * wedge;
        let volume = measure_to(&m.body, 1e-13).unwrap().volume;
        assert!(
            (volume - truth).abs() <= 1e-9,
            "{short}: {volume} vs {truth}, over the mitre by {}",
            volume - mitred
        );
        let bad = violations(&m.body.edit(), Tolerance::default());
        assert!(bad.is_empty(), "{short}: {bad:?}");
    }
    // a bar 0.1 thick short of the axis: the wedges stand out of its near side
    let m = bend_between_legs(&region(&[bar(0.1)]), radius, theta, [10.0, 10.0]).unwrap();
    let mitred = mitred_volume(6.0 * (0.1 + e), 6.0 * 0.005, 3.0 * e * e, theta, 20.0);
    let truth = mitred + 6.0 * 2.0 * strip_in_hole(e, theta, 0.1);
    let volume = measure_to(&m.body, 1e-13).unwrap().volume;
    assert!((volume - truth).abs() <= 1e-9, "thin: {volume} vs {truth}");
}

/// The area of the strip `0 <= x <= e`, `d >= 0` of one leg that lies farther than `short` short of
/// the axis for the other, over a turn `theta` past a quarter: the triangle under the line
/// `x cos theta + d sin theta = -short`.
fn strip_in_hole(e: f64, theta: f64, short: f64) -> f64 {
    let (s, c) = fmath::sin_cos(theta);
    // the line meets d = 0 at x0; past it the strip is in the hole up to d(x) = (-short - x c) / s
    let x0 = -short / c;
    if x0 >= e {
        return 0.0;
    }
    0.5 * (e - x0) * (-short - e * c) / s
}

/// Row `PF5371`, the same rule on other sections and legs: a round bar, a hole short of the axis,
/// legs of different lengths and legs that just hold the other leg's corner.
#[test]
fn a_mitred_bend_holds_for_a_round_a_hole_and_short_legs() {
    let mut faults = Vec::new();
    for (radius, theta, e) in [(8.0, 0.2, 1e-3), (2.0, 1.0, 1e-2), (1000.0, 0.05, 1.6e-2)] {
        // a round bar of radius 3, its far cap `e` high
        let c = 3.0 - e;
        let round = Region::new(
            vec![Segment::circle(
                Point2::new(radius - c, 0.0),
                3.0,
                Sense::Forward,
            )],
            Vec::new(),
            doc().resolution(),
        )
        .unwrap();
        let h = (9.0 - c * c).sqrt();
        let far = 2.0 / 3.0 * h * h * h - c * (9.0 * fmath::atan2(h, c) - c * h);
        let truth = mitred_volume(9.0 * PI, c * 9.0 * PI + far, far, theta, 20.0);
        let made = bend_between_legs(&round, radius, theta, [10.0, 10.0]);
        if let Some(f) = mitred_fault(made, truth, 5) {
            faults.push(format!(
                "round, radius {radius}, theta {theta}, e {e:e}: {f}"
            ));
        }
        let outer = polygon(&[
            [radius - 6.0, -3.0],
            [radius + e, -3.0],
            [radius + e, 3.0],
            [radius - 6.0, 3.0],
        ]);
        // a square hole from 3 to `short` short of the axis, 2 high
        for short in [1.0, 1e-3] {
            let hole = polygon(&[
                [radius - 3.0, -1.0],
                [radius - 3.0, 1.0],
                [radius - short, 1.0],
                [radius - short, -1.0],
            ]);
            let area = 6.0 * (6.0 + e) - 2.0 * (3.0 - short);
            let near = 108.0 - (9.0 - short * short);
            let truth = mitred_volume(area, near, 3.0 * e * e, theta, 20.0);
            let made =
                bend_between_legs(&region(&[outer.clone(), hole]), radius, theta, [10.0, 10.0]);
            // the hole's two sides square to the axis are one face each, the others three
            if let Some(f) = mitred_fault(made, truth, 17) {
                faults.push(format!(
                    "hole {short} short, radius {radius}, theta {theta}, e {e:e}: {f}"
                ));
            }
        }
        let long = 1.01 * e * fmath::sin(theta) + 2e-5;
        for legs in [[10.0, 2.0], [long, 10.0]] {
            let made =
                bend_between_legs(&region(core::slice::from_ref(&outer)), radius, theta, legs);
            let truth = mitred_volume(
                6.0 * (6.0 + e),
                108.0,
                3.0 * e * e,
                theta,
                legs[0] + legs[1],
            );
            if let Some(f) = mitred_fault(made, truth, 9) {
                faults.push(format!(
                    "legs {legs:?}, radius {radius}, theta {theta}, e {e:e}: {f}"
                ));
            }
        }
    }
    assert!(
        faults.is_empty(),
        "{}:\n{}",
        faults.len(),
        faults.join("\n")
    );
}

/// Row `PF5371`: legs `over` longer than the mitre past the axis, `e tan(theta / 2)`. The other
/// leg's corner beside the bend lies `e sin(theta)` along the leg, which is farther up to a
/// quarter turn. A leg that holds it is mitred, sound and to the truth. Past a shorter leg's end
/// the corner stands out behind the profile's first place, so the mitre is not all the profile
/// sweeps: the bend is swept by sides as before, and is refused by name or is the swept solid,
/// that corner with it (its volume here; its faces are open in row `PF6905`, and so is all of it
/// for two legs at a small radius that end within the resolution of their mitre).
#[test]
fn a_mitred_bends_legs_run_past_their_mitres() {
    let mut faults = Vec::new();
    for (radius, theta, e) in [(8.0, 0.2, 1e-3), (2.0, 1.0, 1e-2), (1000.0, 0.05, 1.6e-2)] {
        let section = region(&[polygon(&[
            [radius - 6.0, -3.0],
            [radius + e, -3.0],
            [radius + e, 3.0],
            [radius - 6.0, 3.0],
        ])]);
        for (over, both) in [
            -1e-3, -9e-6, 0.0, 9e-6, 1.1e-5, 3e-5, 5e-5, 1e-4, 1e-3, 3e-3, 1e-2,
        ]
        .iter()
        .flat_map(|&o| [(o, true), (o, false)])
        {
            let leg = e * fmath::tan(0.5 * theta) + over;
            if leg <= 1e-5 {
                continue;
            }
            let what =
                format!("radius {radius}, theta {theta}, e {e:e}, over {over:e}, both {both}");
            let legs = [leg, if both { leg } else { 10.0 }];
            let made = bend_between_legs(&section, radius, theta, legs);
            let corner = e * fmath::sin(theta);
            if over > 1e-5 && leg < corner {
                // the triangle of the other leg past this leg's end: its corner, and where the end
                // cuts that leg's outer side and its end by the bend
                let (outer, inner) = (e - over * fmath::tan(theta), leg / fmath::tan(theta));
                let past = 0.5 * (corner - leg) * (outer - inner);
                let truth = mitred_volume(
                    6.0 * (6.0 + e),
                    108.0,
                    3.0 * e * e,
                    theta,
                    legs[0] + legs[1],
                ) + 6.0 * past * if both { 2.0 } else { 1.0 };
                match made {
                    Err(MakeError::Unsupported(_) | MakeError::Refused(_)) => {}
                    Ok(m) => {
                        let volume = measure_to(&m.body, 1e-13).unwrap().volume;
                        if (volume - truth).abs() > 1e-9 {
                            faults.push(format!("{what}: {volume} vs {truth}, past the end"));
                        }
                    }
                    Err(other) => faults.push(format!("{what}: {other:?}")),
                }
                continue;
            }
            if over <= 1e-5 {
                // both legs so short at the small radius still come out of the union of the
                // sides, with faults (row `PF6905`)
                let open = both && radius < 5.0;
                if !open && !matches!(made, Err(MakeError::Unsupported(_) | MakeError::Refused(_)))
                {
                    faults.push(format!("{what}: {:?}", made.map(|m| m.body.faces().len())));
                }
                continue;
            }
            match made {
                Ok(m) => {
                    assert_full(&m.body, &what);
                    let bad = violations(&m.body.edit(), Tolerance::default());
                    let truth = mitred_volume(
                        6.0 * (6.0 + e),
                        108.0,
                        3.0 * e * e,
                        theta,
                        legs[0] + legs[1],
                    );
                    let volume = measure_to(&m.body, 1e-13).unwrap().volume;
                    let faces = m.body.faces().len();
                    // the leg's direction is read from its ends, `leg` apart and rounded at
                    // the path's size: the section's moment about the path turned by that
                    let size = 2.0 * radius + 20.0;
                    let turned = 8.0 * f64::EPSILON * size / leg * 6.0 * (6.0 + e) * 6.0;
                    if !bad.is_empty()
                        || faces != 9
                        || !m.body.removed().is_empty()
                        || (volume - truth).abs() > turned + 1e-9
                    {
                        faults.push(format!(
                            "{what}: {bad:?}, {faces} faces, {volume} vs {truth}, removed {:?}",
                            m.body.removed()
                        ));
                    }
                }
                Err(other) => faults.push(format!("{what}: {other:?}")),
            }
        }
    }
    assert!(
        faults.is_empty(),
        "{}:\n{}",
        faults.len(),
        faults.join("\n")
    );
}

/// Row `PF5371`: two bends turning opposite ways with one leg between, the square reaching `e`
/// past both axes. The leg is parted between the two mitres; each bend adds its own sector and
/// takes its own overlap once.
#[test]
fn a_leg_between_two_mitred_bends_is_parted_between_them() {
    let (radius, theta, e) = (4.0, 0.2, 2e-3);
    let (s, c) = fmath::sin_cos(theta);
    let section = region(&[polygon(&[
        [-radius - e, -3.0],
        [radius + e, -3.0],
        [radius + e, 3.0],
        [-radius - e, 3.0],
    ])]);
    let a = p3(0.0, 0.0, 10.0);
    let b = p3(radius - radius * c, 0.0, 10.0 + radius * s);
    let d = p3(b.x + 5.0 * s, 0.0, b.z + 5.0 * c);
    // the second bend's centre lies on the other side of the path
    let other = p3(d.x - radius * c, 0.0, d.z + radius * s);
    let end = p3(other.x + radius, 0.0, other.z);
    let made = sweep(
        &section,
        &plain(),
        &path(&[
            line(Point3::ORIGIN, a),
            Piece::Arc {
                centre: p3(radius, 0.0, 10.0),
                axis: unit(0.0, 1.0, 0.0),
                start: a,
                angle: theta,
            },
            line(b, d),
            Piece::Arc {
                centre: other,
                axis: unit(0.0, -1.0, 0.0),
                start: d,
                angle: theta,
            },
            line(end, p3(end.x, 0.0, end.z + 10.0)),
        ]),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    );
    let width = 2.0 * radius + e;
    let area = 6.0 * (2.0 * (radius + e));
    let (near, far) = (3.0 * width * width, 3.0 * e * e);
    let truth = mitred_volume(area, 2.0 * near, 2.0 * far, theta, 25.0);
    // the two caps, the two flat sides, and on each side of the path three legs and one bend
    let fault = mitred_fault(made, truth, 12);
    assert!(fault.is_none(), "{fault:?}");
}

/// The area of polygon `p`, the integral over it of the distance to the line `x = at` short of the
/// line, and the same past it.
fn about_line(p: &[[f64; 2]], at: f64) -> [f64; 3] {
    let part = |side: f64| {
        let mut q: Vec<[f64; 2]> = Vec::new();
        for (a, b) in p.iter().zip(p.iter().cycle().skip(1)) {
            let (ma, mb) = (side * (a[0] - at), side * (b[0] - at));
            if ma >= 0.0 {
                q.push([ma, a[1]]);
            }
            if (ma > 0.0 && mb < 0.0) || (ma < 0.0 && mb > 0.0) {
                q.push([0.0, a[1] + ma / (ma - mb) * (b[1] - a[1])]);
            }
        }
        q.iter()
            .zip(q.iter().cycle().skip(1))
            .map(|(a, b)| (a[0] + b[0]) * (a[0] * b[1] - b[0] * a[1]) / 6.0)
            .sum::<f64>()
            .abs()
    };
    let area = p
        .iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(a, b)| 0.5 * (a[0] * b[1] - b[0] * a[1]))
        .sum();
    [area, part(-1.0), part(1.0)]
}

/// Row `PF5371`: a side that rises along the axis by `rise` over a length of 1 and passes the axis
/// by 2e-6, its cut end one vertex with the profile's corner past it (turned on a leg by the
/// resolution or less). Rising by no more than the resolution it turns as a plane, at its middle
/// height, which every edge of the face records its distance from; above it, as its own cone. What
/// the flattening moves the volume by the body records (`PF7446`). So too a
/// side that passes the axis by 1, far away, where the part of it that turns rises by less than the
/// path's own coordinates round by.
#[test]
fn a_nearly_square_side_cut_at_a_mitred_bends_axis_records_its_plane() {
    let (radius, theta) = (2.0, 1.0);
    let mut faults = Vec::new();
    let near = [1e-9, 5e-6, 9.9e-6, 1.01e-5, 2e-5, 1e-3].map(|rise| (rise, 2e-6, 0.0));
    for (rise, e, x) in near.into_iter().chain([(1e-7, 1.0, 2e7)]) {
        let points = [
            [-4.0, -3.0],
            [radius + e, -3.0],
            [radius + e, 0.0],
            [radius - 1.0, rise],
            [-4.0, -1.0],
        ];
        let made = bend_between_legs_at(&region(&[polygon(&points)]), radius, theta, [10.0; 2], x);
        let m = match made {
            Ok(m) => m,
            Err(e) => {
                faults.push(format!("{rise:e} at {x:e}: {e:?}"));
                continue;
            }
        };
        let [area, near, far] = about_line(&points, radius);
        let truth = mitred_volume(area, near, far, theta, 20.0);
        let volume = measure_to(&m.body, 1e-13).unwrap().volume;
        let flat = rise <= 1e-5;
        // (the body's points round by `x * EPSILON`, over at most 1000 of area)
        let removed: f64 = m.body.removed().iter().map(|r| r.bound).sum();
        let rounding = 1e-9 + 1e3 * x * f64::EPSILON;
        let allowed = rounding + if flat { removed } else { 0.0 };
        if removed > rounding + 0.5 * rise * theta {
            faults.push(format!("{rise:e} at {x:e}: records {removed:e}"));
        }
        let full = scx_check::check(
            &m.body,
            &mut PlainCx::new().cx(&doc()),
            scx_check::Scope::Full,
        );
        let clean = full
            .as_ref()
            .is_ok_and(|f| f.list.is_empty() && f.undecided.is_empty());
        let bad = violations(&m.body.edit(), Tolerance::default());
        // how far each edge runs off its plane, and what its use records of that; the merged
        // vertex stands off some by the bit past the axis that went with it
        let mut most = 0.0_f64;
        let mut short = Vec::new();
        for f in m.body.faces() {
            for u in f.loops().flat_map(|l| l.uses().collect::<Vec<_>>()) {
                let edge = u.edge();
                let (
                    Surface::Plane(plane),
                    EdgeShape::Curve {
                        curve,
                        interval: along,
                    },
                ) = (f.surface(), edge.shape())
                else {
                    continue;
                };
                let n = plane.frame().z().as_vec();
                // the planes nearly square to the axis, whose heights do not round with `x`
                if n.y.abs() < 0.9 {
                    continue;
                }
                let off = (0..=8)
                    .map(|k| along.min() + (along.max() - along.min()) * f64::from(k) / 8.0)
                    .map(|t| (curve.point(t) - plane.frame().origin()).dot(n).abs())
                    .fold(0.0, f64::max);
                let bound = u.bound().map_or(0.0, |b| b.acc.length().mm());
                most = most.max(off);
                // (to the rounding of a coordinate there)
                if off > bound + 1e-12 + x * f64::EPSILON {
                    short.push((off, bound));
                }
            }
        }
        // the plane at the middle height is half the rise of what turns off its ends
        let flattened = (most - 0.5 * rise / (1.0 + e)).abs() <= 1e-3 * rise + 1e-12;
        if !clean
            || !bad.is_empty()
            || (volume - truth).abs() > allowed
            || !short.is_empty()
            || (flat && !flattened)
        {
            faults.push(format!(
                "{rise:e} at {x:e}: clean {clean}, {bad:?}, volume off {:e} of {allowed:e}, uses {short:?}, off a plane by {most:e}",
                volume - truth
            ));
        }
    }
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

/// Row `PF5371`: a side nearly along the axis, from 1 past it to `short` of it, over a turn of 2:
/// its vertex short of the axis turns on an edge longer than the resolution, though it lies nearer
/// the axis than that. Its wall is the cone to its cut on the axis: no cylinder reaches there.
#[test]
fn a_side_nearly_along_a_mitred_bends_axis_turns_as_its_cone() {
    let (radius, theta) = (2.0, 2.0);
    let mut faults = Vec::new();
    for (e, short) in [
        (8e-6, 7e-6),
        (1e-3, 7e-6),
        (1e-3, 9.9e-6),
        (1e-3, 1.1e-5),
        (1e-3, 1e-3),
    ] {
        let points = [
            [-4.0, -3.0],
            [radius + e, -3.0],
            [radius - short, 3.0],
            [-4.0, 3.0],
        ];
        let [area, near, far] = about_line(&points, radius);
        let truth = mitred_volume(area, near, far, theta, 20.0);
        let made = bend_between_legs(&region(&[polygon(&points)]), radius, theta, [10.0; 2]);
        let faces = made.as_ref().map_or(0, |m| m.body.faces().len());
        if let Some(f) = mitred_fault(made, truth, faces) {
            faults.push(format!("{e:e} {short:e}: {f}"));
        }
    }
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

/// Each use of a line or a circle on a plane or a cone: its face, its place in the loop, how far
/// its edge stands off its pcurve at most over nine paired points, and what its record says.
fn off_their_walls(b: &Brep) -> Vec<(FaceId, usize, f64, f64)> {
    let mut out = Vec::new();
    for f in b.faces() {
        let s = f.surface();
        if !matches!(s, Surface::Plane(_) | Surface::Cone(_)) {
            continue;
        }
        for (k, u) in f.uses().enumerate() {
            let (EdgeShape::Curve { curve, interval }, UseGeom::Pcurve { curve: pc, .. }) =
                (u.edge().shape(), &u.record().geom)
            else {
                continue;
            };
            let off = (0..=8)
                .map(|n| interval.min() + (interval.max() - interval.min()) * f64::from(n) / 8.0)
                .map(|t| {
                    let p = pc.point(t);
                    (s.point(p) - curve.point(t)).length()
                })
                .fold(0.0, f64::max);
            let bound = u.bound().map_or(0.0, |b| b.acc.length().mm());
            out.push((f.id(), k, off, bound));
        }
    }
    out
}

/// A pointed bar's sweep along `pieces`, its tip `short` short of a bend's axis at `x = radius` in
/// the section (`toward` the side the axis is on) and turned in place: the volume `truth(area, near)`
/// to 1e-9 and what the body says it leaves out, Full and testkit clean, no use's record above the
/// resolution; and with any one record of a gap over 1e-7 on a cone taken away, that gap found.
/// With it, how many such records there are.
fn tip_in_place(
    (radius, short, tall): (f64, f64, f64),
    pieces: &[Piece],
    (x, toward): (f64, f64),
    truth: impl Fn(f64, f64) -> f64,
) -> Result<usize, String> {
    let points = [
        [radius - 6.0, -tall],
        [radius - 1.0, -tall],
        [radius - short, 0.0],
        [radius - 1.0, tall],
        [radius - 6.0, tall],
    ];
    let [area, near, _] = about_line(&points, radius);
    let mut seen: Vec<[f64; 2]> = points.iter().map(|p| [toward * p[0], p[1]]).collect();
    if toward < 0.0 {
        seen.reverse();
    }
    let start = plain();
    let start = Frame::new(p3(x, 0.0, 0.0), start.z().as_vec(), start.x().as_vec()).unwrap();
    let m = sweep(
        &region(&[polygon(&seen)]),
        &start,
        &path(pieces),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .map_err(|e| format!("{e:?}"))?;
    let full = scx_check::check(
        &m.body,
        &mut PlainCx::new().cx(&doc()),
        scx_check::Scope::Full,
    );
    let clean = full
        .as_ref()
        .is_ok_and(|f| f.list.is_empty() && f.undecided.is_empty());
    let bad = violations(&m.body.edit(), Tolerance::default());
    let volume = measure_to(&m.body, 1e-13)
        .map_err(|e| format!("{e:?}"))?
        .volume;
    let left_out: f64 = m.body.removed().iter().map(|r| r.bound).sum();
    let swept = truth(area, near);
    let off = (volume - swept).abs();
    let (mut most, mut said) = (0.0_f64, 0);
    let mut idle = Vec::new();
    // no more than its use says, to the rounding of points this far out
    let size = m
        .body
        .vertices()
        .map(|v| (v.point() - Point3::ORIGIN).length());
    let rounding = 64.0 * f64::EPSILON * size.fold(1.0, f64::max);
    let silent: Vec<_> = off_their_walls(&m.body)
        .into_iter()
        .filter(|&(_, _, off, bound)| off > bound + rounding)
        .collect();
    for f in m.body.faces() {
        for (l, lp) in f.loops().enumerate() {
            for (k, u) in lp.uses().enumerate() {
                let bound = u.bound().map_or(0.0, |b| b.acc.length().mm());
                most = most.max(bound);
                if bound <= 1.1e-7 || !matches!(f.surface(), Surface::Cone(_)) {
                    continue;
                }
                said += 1;
                let mut bare = m.body.edit();
                bare.face_mut(f.id()).unwrap().loops[l].uses[k].bound = None;
                if !violations(&bare, Tolerance::default()).contains(&Invariant::PcurveOffEdge) {
                    idle.push((f.id(), k, bound));
                }
            }
        }
    }
    // between two legs the tip's place is on both of their lines: the volume is the bar's own
    // (to the rounding of a bar 1000 tall, or far away)
    let mut allowed = 1e-9 + 1e-12 * swept;
    if pieces.len() != 3 {
        allowed += left_out;
    }
    // with one leg the tip is where that leg's line meets the cap, `short tan T` from its place on
    // the leg: `turns` takes it to twice the places' own spread and the resolution
    let reach = if pieces.len() == 2 {
        2.0 * short + 1e-5
    } else {
        1e-5
    };
    if clean
        && bad.is_empty()
        && off <= allowed
        && most <= reach
        && idle.is_empty()
        && silent.is_empty()
    {
        Ok(said)
    } else {
        Err(format!(
            "clean {clean}, {bad:?}, volume off {off:e} of {allowed:e}, records to {most:e}, idle {idle:?}, silent {silent:?}"
        ))
    }
}

/// Row `PF7114`: a pointed bar whose tip lies up to the resolution short of a bend's axis, its
/// circle there no longer than that: the tip turns in place, one vertex for its places. Its slanted
/// sides' edges leave their planes and cones for it, and each use records by how much; before, they
/// recorded nothing (testkit `PcurveOffEdge`), or no pcurve was found (`NeedsFit`). The pin builds
/// each with its 17 faces, up to 2.7e-5 mm3 too much. Either way round, far along x, 1000 tall,
/// from the bend, the bend alone, and a closed path that starts halfway round a bend.
#[test]
fn a_tip_turned_in_place_records_how_far_its_edges_leave_their_walls() {
    let mut faults = Vec::new();
    for (radius, theta, short) in [
        (2.0, 2.0, 1e-6),
        (2.0, 1.0, 9e-6),
        (2.0, 1.0, 3e-6),
        (1000.0, 1.0, 9e-6),
        (1000.0, 1.0, 1e-5),
        (1000.0, 0.3, 1.5e-5),
        (2.0, 0.05, 1e-5),
        (2.0, 3.0, 3e-6),
    ] {
        let (s, c) = fmath::sin_cos(theta);
        let legs = |x: f64, toward: f64, foot: f64| {
            let end = p3(x + toward * (radius - radius * c), 0.0, foot + radius * s);
            [
                line(p3(x, 0.0, 0.0), p3(x, 0.0, foot)),
                Piece::Arc {
                    centre: p3(x + toward * radius, 0.0, foot),
                    axis: unit(0.0, toward, 0.0),
                    start: p3(x, 0.0, foot),
                    angle: theta,
                },
                line(end, p3(end.x + toward * 10.0 * s, 0.0, end.z + 10.0 * c)),
            ]
        };
        for (tall, x, toward) in [
            (3.0, 0.0, 1.0),
            (3.0, 0.0, -1.0),
            (3.0, 2000.0, 1.0),
            (1000.0, 2000.0, 1.0),
        ] {
            let truth = |area: f64, near: f64| 20.0 * area + theta * near;
            match tip_in_place(
                (radius, short, tall),
                &legs(x, toward, 10.0),
                (x, toward),
                truth,
            ) {
                Ok(0) => faults.push(format!("{radius} {theta} {short:e}: nothing recorded")),
                Ok(_) => {}
                Err(f) => faults.push(format!(
                    "{radius} {theta} {short:e}, {tall} tall at {x} toward {toward}: {f}"
                )),
            }
        }
        for (pieces, leg) in [(2, 10.0), (1, 0.0)] {
            let truth = |area: f64, near: f64| leg * area + theta * near;
            // a bend alone of radius 1000 is refused from the resolution on (`TightArc`,
            // `ShortPiece`), before its walls are asked
            if pieces == 1 && radius > 2.0 && short >= 1e-5 {
                continue;
            }
            let way = legs(0.0, 1.0, 0.0);
            let way = &way[1..=pieces];
            if let Err(f) = tip_in_place((radius, short, 3.0), way, (0.0, 1.0), truth) {
                faults.push(format!(
                    "{radius} {theta} {short:e}, {pieces} pieces from the bend: {f}"
                ));
            }
        }
    }
    // a square path of radius 2, from halfway round a bend
    for short in [1e-6, 5e-6] {
        let (radius, eighth) = (2.0, FRAC_PI_4);
        let mut pieces = Vec::new();
        let (mut at, mut heading) = (Point3::ORIGIN, 0.0_f64);
        let bend = |at: &mut Point3, heading: &mut f64, turn: f64| {
            let (s, c) = fmath::sin_cos(*heading);
            let centre = p3(at.x + radius * c, 0.0, at.z - radius * s);
            let piece = Piece::Arc {
                centre,
                axis: unit(0.0, 1.0, 0.0),
                start: *at,
                angle: turn,
            };
            *heading += turn;
            let (s, c) = fmath::sin_cos(*heading);
            *at = p3(centre.x - radius * c, 0.0, centre.z + radius * s);
            piece
        };
        pieces.push(bend(&mut at, &mut heading, eighth));
        for k in 0..4 {
            let (s, c) = fmath::sin_cos(heading);
            let to = p3(at.x + 24.0 * s, 0.0, at.z + 24.0 * c);
            pieces.push(line(at, to));
            at = to;
            let turn = if k == 3 { eighth } else { FRAC_PI_2 };
            pieces.push(bend(&mut at, &mut heading, turn));
        }
        let truth = |area: f64, near: f64| 96.0 * area + 2.0 * PI * near;
        if let Err(f) = tip_in_place((radius, short, 3.0), &pieces, (0.0, 1.0), truth) {
            faults.push(format!("closed from halfway round a bend, {short:e}: {f}"));
        }
    }
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

/// A pointed bar 6 mm tall, its tip `short` short of the axis `y = 0`'s bend of radius 2 and turn
/// `theta`, swept along the bend with the legs asked for, at `y`.
fn short_tip(short: f64, theta: f64, legs: [bool; 2], y: f64, toward: f64) -> Brep {
    short_tip_from(short, theta, legs, p3(0.0, y, 0.0), toward)
}

/// [`short_tip`] with the bend's start at `o`.
fn short_tip_from(short: f64, theta: f64, legs: [bool; 2], o: Point3, toward: f64) -> Brep {
    let points = [
        [-4.0, -3.0],
        [1.0, -3.0],
        [2.0 - short, 0.0],
        [1.0, 3.0],
        [-4.0, 3.0],
    ];
    bar_from(&points, theta, legs, o, toward)
}

/// The bar of section `points` swept round a bend of radius 2 and turn `theta` starting at `o`, the
/// axis at `x = 2` in the section, with the legs asked for, 10 long; `toward` -1 mirrors it.
fn bar_from(points: &[[f64; 2]], theta: f64, legs: [bool; 2], o: Point3, toward: f64) -> Brep {
    let (s, c) = fmath::sin_cos(theta);
    let end = p3(o.x + toward * (2.0 - 2.0 * c), o.y, o.z + 2.0 * s);
    let mut pieces = vec![Piece::Arc {
        centre: p3(o.x + toward * 2.0, o.y, o.z),
        axis: unit(0.0, toward, 0.0),
        start: o,
        angle: theta,
    }];
    if legs[0] {
        pieces.insert(0, line(p3(o.x, o.y, o.z - 10.0), o));
    }
    if legs[1] {
        let to = p3(end.x + toward * 10.0 * s, o.y, end.z + 10.0 * c);
        pieces.push(line(end, to));
    }
    let mut seen: Vec<[f64; 2]> = points.iter().map(|p| [toward * p[0], p[1]]).collect();
    if toward < 0.0 {
        seen.reverse();
    }
    let start = plain();
    let at = p3(o.x, o.y, o.z - if legs[0] { 10.0 } else { 0.0 });
    let start = Frame::new(at, start.z().as_vec(), start.x().as_vec()).unwrap();
    sweep(
        &region(&[polygon(&seen)]),
        &start,
        &path(&pieces),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_or_else(|e| panic!("{points:?} {theta} {legs:?} from {o:?}: {e:?}"))
    .body
}

/// Row `PF7114`: a tip 5e-7 short at a turn of 0.001, so far out that its places in the two sections
/// round to one point. It still turns on a circle of that radius: the cone's pole says so and the
/// vertex does. With the tip on the axis neither has anything to say.
#[test]
fn a_tip_whose_places_round_to_one_records_the_circle_it_turns() {
    let far = p3(65_536.0, 0.0, 16_777_216.0);
    let poles = |b: &Brep| -> Vec<f64> {
        let mut out = Vec::new();
        for f in b.faces() {
            if !matches!(f.surface(), Surface::Cone(_)) {
                continue;
            }
            for u in f.uses() {
                if matches!(u.edge().shape(), EdgeShape::Collapsed) {
                    out.push(u.bound().map_or(0.0, |b| b.acc.length().mm()));
                }
            }
        }
        out
    };
    let vertices = |b: &Brep| -> Vec<f64> {
        b.vertices()
            .filter_map(|v| v.accuracy().map(|a| a.acc.length().mm()))
            .collect()
    };
    let b = short_tip_from(5e-7, 0.001, [true; 2], far, 1.0);
    // the arc it turns leaves the vertex by its chord, 5e-7 x 0.001, enclosed at this rounding
    let said = poles(&b);
    assert!(said.len() == 2, "{said:?}");
    assert!(said.iter().all(|&s| s >= 5e-10), "{said:?}");
    // the vertex allows for the whole circle
    let said = vertices(&b);
    assert!(said.len() == 1 && said[0] >= 4.9e-7, "{said:?}");
    let b = short_tip_from(0.0, 0.001, [true; 2], far, 1.0);
    // (the apex is read back from the cone's frame and slope, to its rounding)
    assert_eq!(poles(&b).len(), 2);
    assert!(vertices(&b).is_empty(), "{:?}", vertices(&b));
    assert!(poles(&b).iter().all(|&s| s == 0.0), "{:?}", poles(&b));
}

/// Row `PF7114`: the tip moves `1e-6 tan(1/2) = 5.463e-7` along its leg, square to `y`. At
/// `y = 2^27` that is under the rounding of the coordinates taken together, and the records say it
/// all the same: each cone's two rims there, and the vertex. The planes along the legs hold the
/// move and say nothing.
#[test]
fn a_tip_turned_in_place_far_along_its_axis_records_its_move() {
    let y = 134_217_728.0;
    let (s, c) = fmath::sin_cos(0.5);
    let step = 1e-6 * s / c;
    for toward in [1.0, -1.0] {
        let b = short_tip(1e-6, 1.0, [true; 2], y, toward);
        let rounding = 8.0 * f64::EPSILON * y;
        let mut rims = 0;
        for (f, k, off, bound) in off_their_walls(&b) {
            assert!(off <= bound + rounding, "{f:?} {k}: {off:e} of {bound:e}");
            let cone = matches!(b.face(f).unwrap().surface(), Surface::Cone(_));
            if cone && bound > 0.0 {
                assert!(bound >= step, "{f:?} {k}: {bound:e} under {step:e}");
                rims += 1;
            }
            assert!(cone || bound == 0.0, "{f:?} {k}: {bound:e} on a plane");
        }
        assert_eq!(rims, 4, "toward {toward}");
        let said: Vec<f64> = b
            .vertices()
            .filter_map(|v| v.accuracy().map(|a| a.acc.length().mm()))
            .collect();
        assert!(said.len() == 1 && said[0] >= step, "{said:?}");
    }
}

/// Row `PF7114`: near a quarter turn with one leg the tip stands between the cap's plane and the
/// leg's line, off both: the cap's edges say so, as the leg's and the cones'.
#[test]
fn a_tip_between_a_cap_and_a_leg_records_both() {
    for legs in [[false, true], [true, false]] {
        let b = short_tip(9e-6, 1.5, legs, 0.0, 1.0);
        let mut planes = 0;
        for (f, k, off, bound) in off_their_walls(&b) {
            assert!(
                off <= bound + 1e-13,
                "{legs:?} {f:?} {k}: {off:e} of {bound:e}"
            );
            let plane = matches!(b.face(f).unwrap().surface(), Surface::Plane(_));
            planes += usize::from(plane && bound > 1e-7);
        }
        // two edges of the cap, and two sides of the leg with two edges each or more
        assert!(planes >= 6, "{legs:?}: {planes}");
    }
}

/// Row `PF7114`: a tip exactly on the axis is its cones' own apex: nothing moved, nothing is
/// recorded.
#[test]
fn a_tip_on_a_bends_axis_records_nothing() {
    for (legs, toward) in [([true; 2], 1.0), ([true; 2], -1.0), ([false, true], 1.0)] {
        let b = short_tip(0.0, 1.0, legs, 0.0, toward);
        for f in b.faces() {
            assert!(
                f.uses().all(|u| u.bound().is_none()),
                "{legs:?} {:?}",
                f.id()
            );
        }
        assert!(b.vertices().all(|v| v.accuracy().is_none()), "{legs:?}");
    }
}

/// What is wrong with `body`, a side of whose profile rises along the axis by `rise`, if anything
/// (row `PF7446`): Full and testkit clean, its volume `truth` within what its mass says of itself,
/// `error.volume` and what it records leaving out (and `truth`'s own rounding here). Laid on the
/// plane at its middle height (a rise over 0 and within the resolution) its volume is `moved` off,
/// and the record alone holds that, `error.volume` aside, and is no more than 4 times it; at rise
/// 0, and past the resolution, it is exact and records nothing.
fn nearly_square_fault(body: &Brep, truth: f64, rise: f64, moved: f64) -> Option<String> {
    let mass = measure_to(body, 1e-13).unwrap();
    let (off, bound) = (mass.volume - truth, mass.removed);
    let slack = mass.error.volume + 32.0 * f64::EPSILON * truth;
    let full =
        scx_check::check(body, &mut PlainCx::new().cx(&doc()), scx_check::Scope::Full).unwrap();
    let bad = violations(&body.edit(), Tolerance::default());
    let clean = full.list.is_empty() && full.undecided.is_empty() && bad.is_empty();
    let held = if rise > 0.0 && rise <= 1e-5 {
        (off - moved).abs() <= slack + 1e-3 * moved.abs()
            && moved.abs() <= bound
            && bound <= 4.0 * moved.abs()
    } else {
        off.abs() <= slack && body.removed().is_empty()
    };
    (!clean || !held).then(|| {
        format!(
            "off {off:e} of {moved:e}, records {bound:e}, slack {slack:e}, clean {clean} {bad:?}"
        )
    })
}

/// The warnings of features left out that `made` gives.
fn removal_warnings(made: &impl scx_brep::op::Outcome) -> usize {
    made.warnings()
        .iter()
        .filter(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }))
        .count()
}

/// The plain frame, and it moved `2^24` along its normal and its `y` axis.
fn plain_and_moved() -> [Frame; 2] {
    let far = 16_777_216.0;
    [Point3::ORIGIN, p3(0.0, far, far)]
        .map(|o| Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap())
}

/// Row `PF7446`: rises far under the rounding of where the frame stands, or of how far out the side
/// reaches, are the profile's own numbers, and move `theta rise width^2 / 12`: 1e-4 mm3 at a width
/// of 401 and 0.0104 at 65535. Each is recorded, once, with one warning, the same in both frames.
#[test]
fn a_rise_under_the_places_rounding_is_recorded_by_a_revolve() {
    for (far, rise) in [
        (402.0, 1.0 / 134_217_728.0),
        (65536.0, 1.0 / 34_359_738_368.0),
    ] {
        for sign in [1.0, -1.0] {
            let points = [[1.0, 0.0], [far, -sign * rise], [far, 3.0], [2.0, 3.0]];
            let made = plain_and_moved().map(|frame| {
                scx_make::revolve(
                    &region(&[polygon(&points)]),
                    &frame,
                    scx_make::Turn::Partial { from: 0.0, to: 1.0 },
                    &mut PlainCx::new().cx(&doc()),
                )
                .unwrap()
            });
            let moved = rise * (far - 1.0) * (far - 1.0) / 12.0;
            // at most three times it, and the rounding of places this far out over the whole area
            let most = 3.03 * moved + 1.2e-15 * far * far * far;
            for m in &made {
                let [r] = m.body.removed() else {
                    panic!("{far}: {:?}", m.body.removed());
                };
                assert!(moved <= r.bound && r.bound <= most, "{moved:e} {r:?}");
                assert_eq!(removal_warnings(m), 1);
            }
            assert_eq!(made[0].body.removed(), made[1].body.removed());
        }
    }
}

/// Row `PF7446`: a revolved side from `2^-27` off the axis to 402, 3 high, its end put on the axis,
/// gains `(e^2 + 402 e) / 2`, 1.5e-6 mm3, wherever the frame stands.
#[test]
fn a_tip_under_the_places_rounding_is_recorded_by_a_revolve() {
    let (e, far) = (1.0 / 134_217_728.0, 402.0);
    for frame in plain_and_moved() {
        let points = [[e, 0.0], [far, 0.0], [far, 3.0]];
        let made = scx_make::revolve(
            &region(&[polygon(&points)]),
            &frame,
            scx_make::Turn::Partial { from: 0.0, to: 1.0 },
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        let gained = 0.5 * (e * e + far * e);
        let [r] = made.body.removed() else {
            panic!("{:?}", made.body.removed());
        };
        assert!(
            gained <= r.bound && r.bound <= 6.03 * gained,
            "{gained:e} {r:?}"
        );
        assert_eq!(removal_warnings(&made), 1);
    }
}

/// The two of [`a_rise_under_the_places_rounding_is_recorded_by_a_revolve`] swept round a lone bend:
/// 1 short of its axis (one wall), and 1 past it (the two sides' revolutions, a record each). The
/// frame moved, the places round by more than the side rises.
#[test]
fn a_rise_under_the_places_rounding_is_recorded_by_a_sweep() {
    let (rho, theta) = (2.0, 1.0);
    for (width, rise) in [
        (401.0, 1.0 / 134_217_728.0),
        (65535.0, 1.0 / 34_359_738_368.0),
    ] {
        for (k, frame) in plain_and_moved().iter().enumerate() {
            for past in [-1.0, 1.0] {
                let near = rho + past;
                let points = [
                    [near - width, -rise],
                    [near, 0.0],
                    [near, 3.0],
                    [near - width, 3.0],
                ];
                let what = format!("frame {k} width {width} past {past}");
                let made = lone_in(frame, &[polygon(&points)], rho, theta)
                    .unwrap_or_else(|x| panic!("{what}: {x:?}"));
                let records = made.body.removed();
                // each part turned: its width, and its own share of the rise
                let parts = if past < 0.0 {
                    vec![width]
                } else {
                    vec![width - past, past]
                };
                assert_eq!(records.len(), parts.len(), "{what}: {records:?}");
                assert_eq!(removal_warnings(&made), parts.len(), "{what}");
                let moved: f64 = (parts.iter().map(|l| rise * l / width * l * l / 12.0)).sum();
                let bound: f64 = records.iter().map(|r| r.bound).sum();
                assert!(theta * moved <= bound, "{what}: {moved:e} {records:?}");
                if k == 0 {
                    assert!(
                        bound <= theta * (3.03 * moved + 5e-15 * width * width * width),
                        "{what}: {moved:e} {records:?}"
                    );
                }
            }
        }
    }
}

/// Row `PF7446`: a section past a lone bend's axis by 1 has a vertex `e` short of it too, which the cut
/// and the revolve put on it: the side from there gains `theta h (e^2 + e R) / 6`, recorded.
#[test]
fn a_vertex_short_of_a_lone_bends_axis_put_on_it_records_what_it_gains() {
    for (k, frame) in plain_and_moved().iter().enumerate() {
        for e in [3e-6, 1.0 / 1_048_576.0] {
            let points = [
                [-4.0, 0.0],
                [3.0, 0.0],
                [3.0, 1.0],
                [2.0 - e, 2.0],
                [-4.0, 4.0],
            ];
            let what = format!("frame {k} short by {e:e}");
            let made = lone_in(frame, &[polygon(&points)], 2.0, 1.0)
                .unwrap_or_else(|x| panic!("{what}: {x:?}"));
            assert_warned_per_record(&made.body, &made.faces.warnings, &what);
            let gained = 2.0 / 6.0 * (e * e + 6.0 * e);
            let bound: f64 = made.body.removed().iter().map(|r| r.bound).sum();
            assert!(
                gained <= bound,
                "{what}: {gained:e} {:?}",
                made.body.removed()
            );
            if k == 0 {
                assert!(
                    bound <= 13.0 * gained,
                    "{what}: {gained:e} {:?}",
                    made.body.removed()
                );
                let [_, near, far] = about_line(&points, 2.0);
                let mass = measure_to(&made.body, 1e-13).unwrap();
                let off = (mass.volume - near - far).abs();
                assert!(off <= mass.removed + mass.error.volume, "{what}: {off:e}");
            }
        }
    }
}

/// Row `PF7446`: a side drawn square to a bend's axis turns its own plane, and nothing is recorded or
/// warned, in a skew frame far off too, where every place is rounded.
#[test]
fn a_side_drawn_square_to_a_bends_axis_records_nothing_in_any_frame() {
    for frame in plain_and_far() {
        for past in [-1.0, 1.0] {
            let near = 2.0 + past;
            let square = polygon(&[[-39.7, 0.1], [near, 0.1], [near, 3.0], [-39.7, 3.0]]);
            let made = lone_in(&frame, &[square], 2.0, 1.0).unwrap();
            assert!(made.body.removed().is_empty(), "{:?}", made.body.removed());
            assert_eq!(removal_warnings(&made), 0);
        }
    }
}

/// Row `PF7446`: the polygon's lowest side rises by `rise` over a width of 41 or 401, round a bend
/// whose axis is 1 past its near end. Laid on the plane at its middle height the bend's volume is
/// off by `theta rise width^2 / 12`; the body said nothing of it.
#[test]
fn a_nearly_square_side_swept_round_a_bend_records_the_volume_it_moves() {
    let (radius, theta) = (2.0, 1.0);
    let mut faults = Vec::new();
    for far in [40.0, 400.0] {
        for rise in [0.0, 1e-6, 9e-6, 1.1e-5] {
            for way in [1.0, -1.0] {
                let points = [[-far, -rise], [1.0, 0.0], [0.0, 3.0], [-far, 3.0]];
                let [area, near, _] = about_line(&points, radius);
                let mut seen = points.map(|p| [way * p[0], p[1]]);
                if way < 0.0 {
                    seen.reverse();
                }
                let made =
                    bend_between_legs(&region(&[polygon(&seen)]), way * radius, theta, [10.0; 2])
                        .unwrap();
                let truth = mitred_volume(area, near, 0.0, theta, 20.0);
                let moved = -theta * rise * (far + 1.0) * (far + 1.0) / 12.0;
                if let Some(f) = nearly_square_fault(&made.body, truth, rise, moved) {
                    faults.push(format!("{far} {rise:e} {way}: {f}"));
                }
                let warned = scx_brep::op::Outcome::warnings(&made)
                    .iter()
                    .any(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }));
                assert_eq!(warned, rise > 0.0 && rise <= 1e-5, "{far} {rise:e} {way}");
            }
        }
    }
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

/// [`a_nearly_square_side_swept_round_a_bend_records_the_volume_it_moves`] by
/// `scx_make::revolve`, through part of a turn and all of it, on either side of the axis.
#[test]
fn a_nearly_square_side_revolved_records_the_volume_it_moves() {
    let mut faults = Vec::new();
    for far in [42.0, 402.0] {
        for rise in [0.0, 1e-6, 9e-6, 1.1e-5] {
            for way in [1.0, -1.0] {
                for full in [false, true] {
                    let points = [[1.0, 0.0], [far, -rise], [far, 3.0], [2.0, 3.0]];
                    let [_, _, moment] = about_line(&points, 0.0);
                    let mut seen = points.map(|p| [way * p[0], p[1]]);
                    if way < 0.0 {
                        seen.reverse();
                    }
                    let (turn, theta) = if full {
                        (scx_make::Turn::Full, TAU)
                    } else {
                        (scx_make::Turn::Partial { from: 0.0, to: 1.0 }, 1.0)
                    };
                    let made = scx_make::revolve(
                        &region(&[polygon(&seen)]),
                        &plain(),
                        turn,
                        &mut PlainCx::new().cx(&doc()),
                    )
                    .unwrap();
                    let moved = -theta * rise * (far - 1.0) * (far - 1.0) / 12.0;
                    if let Some(f) = nearly_square_fault(&made.body, theta * moment, rise, moved) {
                        faults.push(format!("{far} {rise:e} {way} {full}: {f}"));
                    }
                }
            }
        }
    }
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

/// Row `PF7446`, a section leaning 0.4 out of the circle's square plane: the side turns a skew
/// line's hyperboloid, laid on its middle plane within the resolution. At `s` along the section its
/// points stand `s + R cos(0.4)` across the turn, so the ring's volume is `TAU` times that moment.
#[test]
fn a_nearly_square_side_of_a_leaning_section_records_the_volume_it_moves() {
    let (radius, lean) = (500.0_f64, 0.4);
    let (sin, cos) = fmath::sin_cos(lean);
    let round = [Piece::Arc {
        centre: Point3::ORIGIN,
        axis: unit(0.0, 0.0, 1.0),
        start: p3(radius, 0.0, 0.0),
        angle: TAU,
    }];
    let mut faults = Vec::new();
    for width in [42.0, 402.0] {
        for rise in [0.0, 1e-6, 9e-6, 1.1e-5] {
            let points = [[-width, -rise], [0.0, 0.0], [0.0, 3.0], [-width, 3.0]];
            let start = Frame::new(
                p3(radius, 0.0, 0.0),
                Vec3::new(sin, -cos, 0.0),
                Vec3::new(cos, sin, 0.0),
            )
            .unwrap();
            let made = sweep(
                &region(&[polygon(&points)]),
                &start,
                &path(&round),
                &PLAIN,
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap();
            let [_, moment, _] = about_line(&points, 0.0);
            let truth = TAU * (radius * cos * width * (3.0 + 0.5 * rise) - moment);
            // the rise's own first moment about the middle, over the width
            let moved = TAU * rise * width * width / 12.0;
            let mass = measure_to(&made.body, 1e-13).unwrap();
            let (off, bound) = (mass.volume - truth, mass.removed);
            let flat = rise > 0.0 && rise <= 1e-5;
            let held = if flat {
                off.abs() <= bound + 1e-11 * truth && off.abs() <= 1.01 * moved + 1e-11 * truth
            } else {
                off.abs() <= 1e-11 * truth && bound == 0.0
            };
            if !held || flat != (bound > 0.0) {
                faults.push(format!(
                    "{width} {rise:e}: off {off:e} of {moved:e}, records {bound:e}"
                ));
            }
        }
    }
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

/// Row `PF7446`: the nearly square side passes a lone bend's axis by 1, so the bend is made of the
/// two sides' revolutions, each with its part of the side on a plane of its own. Each records what
/// it moves, and the sweep warns of each.
#[test]
fn a_nearly_square_side_past_a_lone_bends_axis_warns_of_each_part() {
    let (radius, theta) = (2.0, 1.0);
    for rise in [0.0, 9e-6] {
        let points = [[-40.0, -rise], [3.0, 0.0], [3.0, 3.0], [-40.0, 3.0]];
        let what = format!("rise {rise:e}");
        let bend = Piece::Arc {
            centre: p3(radius, 0.0, 0.0),
            axis: unit(0.0, 1.0, 0.0),
            start: Point3::ORIGIN,
            angle: theta,
        };
        let made = sweep(
            &region(&[polygon(&points)]),
            &plain(),
            &path(&[bend]),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        assert_full(&made.body, &what);
        assert_warned_per_record(&made.body, &made.faces.warnings, &what);
        assert_eq!(made.body.removed().len(), if rise > 0.0 { 2 } else { 0 });
        let [_, near, far] = about_line(&points, radius);
        let mass = measure_to(&made.body, 1e-13).unwrap();
        let off = mass.volume - theta * (near + far);
        assert!(
            off.abs() <= mass.removed + 1e-9,
            "{what}: {off:e} of {:e}",
            mass.removed
        );
    }
}

/// Row `PF7446`: a revolved profile's tip 3e-6 from the axis is put on it; the body gains what
/// lies between the two sides there and them, which it records.
#[test]
fn a_revolved_tip_put_on_the_axis_records_the_volume_it_gains() {
    for tip in [0.0, 3e-6] {
        let points = [[tip, 0.0], [5.0, -2.0], [5.0, 3.0]];
        let [_, _, moment] = about_line(&points, 0.0);
        let made = scx_make::revolve(
            &region(&[polygon(&points)]),
            &plain(),
            scx_make::Turn::Partial { from: 0.0, to: 1.0 },
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        let mass = measure_to(&made.body, 1e-13).unwrap();
        let (off, bound) = (mass.volume - moment, mass.removed);
        assert!(off.abs() <= bound + 1e-10, "{tip:e}: {off:e} of {bound:e}");
        assert_eq!(tip > 0.0, bound > 0.0);
        assert!(tip == 0.0 || off.abs() > 1e-6, "{off:e}");
    }
}

/// Row `PF7330`: a tip short of the axis of a turn near a half one, between two legs: their lines
/// meet `e / cos(theta / 2)` from the axis, too far for one vertex (refused `TightArc`), so it
/// stands at the foot of its places on the axis. The legs' edges leave their planes for it by up
/// to `e`, and their records and the cones' say so. The pin builds the bar with 17 faces.
#[test]
fn a_tip_near_a_half_turn_stands_on_the_axis() {
    for (short, theta) in [(3e-6, 3.0), (4.5e-6, 2.9), (3e-6, 3.1)] {
        for (y, toward) in [(0.0, 1.0), (0.0, -1.0), (1000.0, 1.0)] {
            let what = format!("{short:e} {theta} {y} {toward}");
            let b = short_tip(short, theta, [true; 2], y, toward);
            assert_full(&b, &what);
            let on = |v: Point3| (v - p3(toward * 2.0, v.y, 0.0)).length() < 1e-12;
            assert_eq!(b.vertices().filter(|v| on(v.point())).count(), 1, "{what}");
            let (mut cones, mut planes) = (0, 0);
            for (f, k, off, bound) in off_their_walls(&b) {
                assert!(
                    off <= bound + 1e-11,
                    "{what}, {f:?} {k}: {off:e} of {bound:e}"
                );
                assert!(bound <= 1.01 * short, "{what}, {f:?} {k}: {bound:e}");
                if bound > 0.3 * short {
                    match b.face(f).unwrap().surface() {
                        Surface::Cone(_) => cones += 1,
                        _ => planes += 1,
                    }
                }
            }
            // two cones with two rims each; two planes on each leg, the rail and the rim of each
            assert_eq!((cones, planes), (4, 8), "{what}");
            // the section's area 6 (5 + 6) / 2 - 6 e / 2, its middle's distance from the axis
            let points = [
                [-4.0, -3.0],
                [1.0, -3.0],
                [2.0 - short, 0.0],
                [1.0, 3.0],
                [-4.0, 3.0],
            ];
            let [area, near, _] = about_line(&points, 2.0);
            let want = 20.0 * area + theta * near;
            let got = measure_to(&b, 1e-13).unwrap().volume;
            assert!((got - want).abs() < 1e-9, "{what}: {got} of {want}");
            let left: f64 = b.removed().iter().map(|r| r.bound).sum();
            assert!(left > 0.0 && left < 1e-2, "{what}: {left:e}");
        }
    }
}

/// Row `PF7330`: the tip's lower side runs to 42 from the axis, rising by `rise`. Within the
/// resolution it turns on its middle plane, which moves `theta rise l^2 / 12`, 0.004 mm3 (row
/// `PF7446`): the tip's own allowance is 2e-4 at most, so only the side's record holds it. Over the
/// resolution it is its cone, and the volume is exact.
#[test]
fn a_tip_near_a_half_turn_beside_a_nearly_square_side_records_what_its_plane_moves() {
    let theta = 3.0;
    let mut faults = Vec::new();
    for (short, rise) in [(3e-6, 9e-6), (1e-6, 9e-6), (3e-6, 1.1e-5), (3e-6, 0.0)] {
        for toward in [1.0, -1.0] {
            let points = [[-40.0, -rise], [2.0 - short, 0.0], [1.0, 3.0], [-40.0, 3.0]];
            let what = format!("{short:e} {rise:e} {toward}");
            let b = bar_from(&points, theta, [true; 2], Point3::ORIGIN, toward);
            assert_full(&b, &what);
            let bad = violations(&b.edit(), Tolerance::default());
            assert!(bad.is_empty(), "{what}: {bad:?}");
            for (f, k, off, bound) in off_their_walls(&b) {
                if off > bound + 1e-11 {
                    faults.push(format!("{what}, {f:?} {k}: {off:e} of {bound:e}"));
                }
            }
            let [area, near, _] = about_line(&points, 2.0);
            let truth = 20.0 * area + theta * near;
            let mass = measure_to(&b, 1e-13).unwrap();
            let (off, slack) = (
                mass.volume - truth,
                mass.error.volume + 32.0 * f64::EPSILON * truth,
            );
            let l = 42.0 - short;
            let flat = rise > 0.0 && rise <= 1e-5;
            let moved = if flat {
                theta * rise * l * l / 12.0
            } else {
                0.0
            };
            let most = b.removed().iter().map(|r| r.bound).fold(0.0, f64::max);
            // the side's own record holds it, not the sum's other terms
            let held = (off + moved).abs() <= slack + 1e-3 * moved
                && if flat {
                    moved <= most && most <= 3.03 * moved
                } else {
                    most <= 3e-4
                };
            if !held {
                faults.push(format!(
                    "{what}: off {off:e} of {moved:e}, slack {slack:e}, {:?}",
                    b.removed()
                ));
            }
        }
    }
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

/// A half turn's legs run side by side: no point holds a tip short of its axis, whatever the legs.
#[test]
fn a_short_tip_is_refused_at_a_half_turn() {
    let points = polygon(&[
        [-4.0, -3.0],
        [1.0, -3.0],
        [2.0 - 3e-6, 0.0],
        [1.0, 3.0],
        [-4.0, 3.0],
    ]);
    let pieces = [
        line(p3(0.0, 0.0, -10.0), p3(0.0, 0.0, 0.0)),
        Piece::Arc {
            centre: p3(2.0, 0.0, 0.0),
            axis: unit(0.0, 1.0, 0.0),
            start: p3(0.0, 0.0, 0.0),
            angle: PI,
        },
        line(p3(4.0, 0.0, 0.0), p3(4.0, 0.0, -10.0)),
    ];
    let start = plain();
    let at = p3(0.0, 0.0, -10.0);
    let start = Frame::new(at, start.z().as_vec(), start.x().as_vec()).unwrap();
    let made = sweep(
        &region(&[points]),
        &start,
        &path(&pieces),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    );
    let e = made.map(|m| m.body.faces().len()).unwrap_err();
    assert!(
        matches!(e, MakeError::Refused(Refusal::TightArc { piece: 1, .. })),
        "{e:?}"
    );
}
