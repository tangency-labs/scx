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

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use scx_brep::op::PlainCx;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, EdgeShape, FaceId, FaceSide};
use scx_curve::Curve;
use scx_make::{
    LawFault, MakeError, Path, PathFrame, Piece, Refusal, Shape, SweepFaces, Unsupported, Wall,
    sweep,
};

/// The plain sweep: no law.
const PLAIN: PathFrame = PathFrame::Shaped(Shape::PLAIN);
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};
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
/// wall of the first whole, which no face can name, so it is refused by name.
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
fn refuses_mitres_that_meet() {
    // A U: the middle piece's mitres lean towards each other, 1 each for a 2-wide square.
    let u = |w: f64| {
        polyline(&[
            Point3::ORIGIN,
            p3(0.0, 0.0, 10.0),
            p3(w, 0.0, 10.0),
            p3(w, 0.0, 0.0),
        ])
    };
    let e = refusal(&[square(2.0)], &plain(), &u(1.5));
    assert!(
        matches!(e, MakeError::Refused(Refusal::MitresMeet { piece: 1 })),
        "{e:?}"
    );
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

/// The part of an annulus strip of radius `r` about a centre 10 from a corner that lies
/// behind the corner's 45 degree mitre and goes with the arc run's cut: the strip's
/// points within `y` of the corner's ray between the circle of radius `r` and the
/// mitre line `x = 10 - y` (inner, `r < 10`), or between the line `x = 10 + y` and the
/// circle (outer, `r > 10`), up to where they meet. `G` is `integral sqrt(r^2 - y^2) dy`.
fn mitre_bite(r: f64, outer: bool) -> f64 {
    let g = |y: f64| 0.5 * y * (r * r - y * y).sqrt() + 0.5 * r * r * fmath::asin(y / r);
    let d = (400.0 - 8.0 * (100.0 - r * r)).sqrt();
    if outer {
        let s = (d - 20.0) / 4.0;
        g(s) - 10.0 * s - 0.5 * s * s
    } else {
        let y = (20.0 - d) / 4.0;
        10.0 * y - 0.5 * y * y - g(y)
    }
}

/// KC-3 (SolidCraft's `cornered`): a 1 x 1 square up `+z` for 10, then a quarter turn of
/// radius 10 about `+y` heading `-x` at a corner. Everything is the extrusion along `y`
/// of a region of the `xz` plane: the arm cut back to the mitre `z - x = 10` (area 10, the
/// mitre's wedges trade), the quarter annulus (5 pi) less the bit of its outer half behind
/// the mitre (all inside the arm), plus the arc run's lead triangle past the mitre (1/8).
#[test]
fn a_corner_on_an_arc_is_mitred_by_its_runs() {
    let pieces = [
        line(Point3::ORIGIN, p3(0.0, 0.0, 10.0)),
        Piece::Arc {
            centre: p3(0.0, 0.0, 20.0),
            axis: unit(0.0, 1.0, 0.0),
            start: p3(0.0, 0.0, 10.0),
            angle: FRAC_PI_2,
        },
    ];
    let (b, faces) = make(&[square(1.0)], &pieces);
    let want = 10.0 + 5.0 * PI + 0.125 - mitre_bite(10.5, true);
    assert_volume(&b, want, "corner on an arc");
    assert_eq!(b.shells().len(), 2);
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
    assert_eq!(faces.walls.len(), 2);
    assert!(faces.start.len() == 1 && faces.end.len() == 1);
}

/// SolidCraft's `non_coplanar_arc_corner_trims_cleanly_along_corner_axis`: up `+y` to the
/// origin, then a quarter turn of radius 10 down into `-z` (heading `+x`), an 8 x 0.2 bar
/// across the corner's plane. The volume is the area times the path's length, `1.6 (20 + 5 pi)`,
/// to SolidCraft's 1e-3; and nothing is left on the arm's side of the mitre below its floor.
#[test]
fn a_corner_on_an_arc_bending_along_the_corner_axis_keeps_its_volume() {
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
    // SolidCraft's bound: the odd cuts make it the area times the length only to 1e-3
    // (the arc run's bit behind the mitre is not odd over the bar)
    let want = 1.6 * (20.0 + 5.0 * PI);
    let got = measure_to(&m.body, 1e-9).unwrap().volume;
    assert!((got - want).abs() <= 1e-3 * want, "volume {got} vs {want}");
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
/// a corner at each end of the arc (the closing corner one of them). A 1 x 1 square: the
/// bar cut back to both mitres (area 20), the half annulus (10 pi) less the bit of its inner
/// half behind each mitre (a sliver of it past the bar), plus each arc lead's triangle past
/// its mitre (1/8), all 1 high.
#[test]
fn a_closed_path_closing_on_an_arc_corner_is_mitred_by_its_runs() {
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
    let m = sweep(
        &region(&[square(1.0)]),
        &frame,
        &path(&pieces),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let want = 20.0 + 10.0 * PI + 2.0 * (0.125 - mitre_bite(9.5, false));
    assert_volume(&m.body, want, "closed D");
    let bad = violations(&m.body.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
    assert!(m.faces.start.is_empty() && m.faces.end.is_empty());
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

/// A profile whose plane misses the path is not carried (SolidCraft carries it from the
/// path's nearest point to travel beside it; the walls need the plane through the start).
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

#[test]
fn refuses_a_closed_path_that_turns_the_profile() {
    // Out of its plane, a closed polyline brings the frame back turned (here by 60
    // degrees: a square's corners would match again only at 90).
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
/// is refused by name.
#[test]
fn a_bar_short_of_the_corner_centres_builds_and_one_past_them_is_refused() {
    let pieces = rounded_rectangle(40.0, 20.0, 2.0);
    let length = rounded_rectangle_length(40.0, 20.0, 2.0);
    let (b, _) = make(&[across(1.9, 1.0)], &pieces);
    assert_closed(&b, 0, 2);
    assert_mass(&b, [3.8 * length, 9.6 * length], "w 1.9");
    let w = 1.999_999;
    let (b, _) = make(&[across(w, 1.0)], &pieces);
    assert_closed(&b, 0, 2);
    assert_volume(&b, 2.0 * w * length, "w 2 - 1e-6");
    let e = refusal(&[across(2.1, 1.0)], &plain(), &pieces);
    assert!(
        matches!(e, MakeError::Refused(Refusal::TightArc { .. })),
        "{e:?}"
    );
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
/// the solid cylinder of radius 6 and height 1.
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
    for (name, pieces, faces) in [("whole", &whole[..], 3), ("halves", &halves[..], 6)] {
        let (b, f) = make(&[across(r, 1.0)], pieces);
        assert_closed(&b, 2, 2);
        assert_eq!(b.faces().len(), faces, "{name}");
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
