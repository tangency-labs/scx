// Written for solidcorex. Apache-2.0.
//! SolidCraft's loft and line-and-arc sweep tests (PF3018 batch B16): from
//! `crates/kernel-solidcore/src/tests.rs` the lofts' pairing of their sections' vertices (the
//! hood profiles, a point against a round end, a point on a straight side, pleated bands, a
//! rectangle to a circle, long strips), flat and smooth lofts, the section order, and the tube
//! sweeps round bends and corners; from `src/surfaces.rs` the lofted sheet through three
//! sections. Restated over scx's `loft`, `loft::matched_sections`, `loft_open`, `sweep`,
//! `boolean` and `split`, each judged against a closed form, an exact count or the full check.
//!
//! Removed on purpose: `flat_loft_sides_are_planar_faces`'s re-recording of the sides as
//! B-spline patches (it reached the application's flatness test through its SMLib record; here
//! a side is planar by its surface), `loft_section_order_gives_the_same_body`'s shell of the
//! basin (here the same box less its inside, which is what the shell is) and its recorded
//! removed volume 41582.028 (here both orders must remove the same), and the
//! `loft_through_sections_whose_match_is_past_the_skins_bound_builds` count against the SMLib
//! wrapper's `MAX_CURVES` (scx has no such bound; the match's counts are held).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods // closed forms in std's libm
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, FRAC_PI_6, PI, TAU};

use scx_boolean::{BooleanOp, Tool, boolean, split};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope, Undecided, Why};
use scx_make::loft::{
    Loft, LoftRules, MatchedSection, Section, loft, loft_open, loft_piecewise, matched_sections,
};
use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_ssi::SsiError;
use scx_surface::Surface;

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn measure(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn volume(b: &Brep) -> f64 {
    measure(b).volume
}

fn centroid(b: &Brep) -> Point3 {
    let m = measure(b);
    Point3::ORIGIN + m.first / m.volume
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: got {got}, want {want} (relative {rel:e})"
    );
}

/// The body checks clean in full and is of `class`.
fn checked(what: &str, b: &Brep, class: Class) {
    let r = run(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == class, "{what}: {r:?}");
}

fn polygon(pts: &[(f64, f64)]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p2(a.0, a.1), p2(b.0, b.1))
        })
        .collect()
}

/// SolidCraft's `Plane::XY.offset(z)`.
fn level(z: f64) -> Frame {
    Frame::new(p3(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

fn at(z: f64, segments: Vec<Segment>) -> Section {
    Section::new(level(z), segments)
}

fn lofted(sections: &[Section]) -> Brep {
    run(|cx| loft(sections, &Loft::new(LoftRules::as_saved()), cx))
        .unwrap()
        .body
}

fn matched(sections: &[Section]) -> Vec<MatchedSection> {
    run(|cx| matched_sections(sections, &Loft::new(LoftRules::as_saved()), &[], cx)).unwrap()
}

/// The ends of `b`'s edges.
fn edge_ends(b: &Brep) -> Vec<(Point3, Point3)> {
    b.edges()
        .map(|e| (e.start().point(), e.end().point()))
        .collect()
}

/// An edge of `b` runs from `p` to `q`.
fn joins(b: &Brep, p: Point3, q: Point3) -> bool {
    edge_ends(b).iter().any(|&(a, c)| {
        (a.distance(p) < 1e-6 && c.distance(q) < 1e-6)
            || (a.distance(q) < 1e-6 && c.distance(p) < 1e-6)
    })
}

/// The far ends of `b`'s edges from `p` that end at `x` = `to_x`.
fn joined_to(b: &Brep, p: Point3, to_x: f64) -> Vec<Point3> {
    edge_ends(b)
        .into_iter()
        .filter_map(|(a, c)| {
            if a.distance(p) < 1e-6 {
                Some(c)
            } else if c.distance(p) < 1e-6 {
                Some(a)
            } else {
                None
            }
        })
        .filter(|q| (q.x - to_x).abs() < 1e-6)
        .collect()
}

/// The `n`-point Gauss-Legendre rule on `[0, 1]` (Newton on the Legendre recurrence).
fn gauss(n: usize) -> Vec<(f64, f64)> {
    let nf = n as f64;
    (1..=n)
        .map(|i| {
            let mut x = (PI * (i as f64 - 0.25) / (nf + 0.5)).cos();
            let mut d = 0.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let kf = k as f64;
                    let p2 = ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf;
                    p0 = p1;
                    p1 = p2;
                }
                d = nf * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / d;
                x -= dx;
                if dx.abs() < 1e-16 {
                    break;
                }
            }
            ((1.0 - x) / 2.0, 1.0 / ((1.0 - x * x) * d * d))
        })
        .collect()
}

/// SolidCraft's `flat_loft_sides_are_planar_faces` (#14346): a loft through three rectangles
/// (20 x 12, 16 x 10, 12 x 8 at z = 0, 10, 20) whose corners lie on straight lines has flat
/// sides: six faces, every one a plane, the body the prismoid `h / 6 (A0 + 4 Amid + A1)`. A
/// loft turned between its ends (a 20 x 20 square to a 12 x 12 one turned 30 degrees) has
/// curved sides: only its two ends are planes.
#[test]
fn flat_loft_sides_are_planar_faces() {
    let rect = |x: f64, y: f64| polygon(&[(-x, -y), (x, -y), (x, y), (-x, y)]);
    let flat = lofted(&[
        at(0.0, rect(10.0, 6.0)),
        at(10.0, rect(8.0, 5.0)),
        at(20.0, rect(6.0, 4.0)),
    ]);
    checked("flat", &flat, Class::Solid);
    assert_eq!(flat.faces().count(), 6);
    let planes = flat
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .count();
    assert_eq!(planes, 6, "every side a plane");
    near(
        volume(&flat),
        20.0 / 6.0 * (240.0 + 4.0 * 160.0 + 96.0),
        1e-9,
        "prismoid",
    );
    let (s, c) = FRAC_PI_6.sin_cos();
    let turned: Vec<(f64, f64)> = [(-6.0, -6.0), (6.0, -6.0), (6.0, 6.0), (-6.0, 6.0)]
        .iter()
        .map(|&(x, y)| (c * x - s * y, s * x + c * y))
        .collect();
    let twisted = lofted(&[at(0.0, rect(10.0, 10.0)), at(20.0, polygon(&turned))]);
    checked("twisted", &twisted, Class::Solid);
    let planes = twisted
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .count();
    assert_eq!(planes, 2, "only the ends are flat");
}

/// The rational quadratic quarter (or less) of the circle of radius `r` from angle `a0` to
/// `a1`, at `t` in `[0, 1]`, and its derivative.
fn conic(r: f64, a0: f64, a1: f64, t: f64) -> ((f64, f64), (f64, f64)) {
    let h = (a1 - a0) / 2.0;
    let w = h.cos();
    let m = (a0 + a1) / 2.0;
    let p = [
        (r * a0.cos(), r * a0.sin()),
        (r / w * m.cos(), r / w * m.sin()),
        (r * a1.cos(), r * a1.sin()),
    ];
    let b = [(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t) * w, t * t];
    let db = [-2.0 * (1.0 - t), 2.0 * (1.0 - 2.0 * t) * w, 2.0 * t];
    let den: f64 = b.iter().sum();
    let dden: f64 = db.iter().sum();
    let nx: f64 = (0..3).map(|k| b[k] * p[k].0).sum();
    let ny: f64 = (0..3).map(|k| b[k] * p[k].1).sum();
    let dnx: f64 = (0..3).map(|k| db[k] * p[k].0).sum();
    let dny: f64 = (0..3).map(|k| db[k] * p[k].1).sum();
    (
        (nx / den, ny / den),
        (
            (dnx * den - nx * dden) / (den * den),
            (dny * den - ny * dden) / (den * den),
        ),
    )
}

/// SolidCraft's `loft_and_sweep`: a 40 x 40 square lofted 40 up to a circle of radius 10,
/// ruled, each side on the rational quarter of the circle between its corners' directions: the
/// section at `s` has area `(1 - s)^2 A_S + s^2 A_C + s (1 - s) M`, `M = 1/2 int (S x C' + C x
/// S')`, so `V = h (A_S / 3 + A_C / 3 + M / 6)`, `M` here by Gauss-Legendre on the rule's own
/// parametrisation (SolidCraft's oracle 35080.725116). Then a disc of radius 3 swept up 30,
/// round a quarter bend of radius 20 and across 30: `pi 9 (60 + 10 pi)`.
#[test]
fn loft_and_sweep() {
    let square = polygon(&[(-20.0, -20.0), (20.0, -20.0), (20.0, 20.0), (-20.0, 20.0)]);
    let circle = vec![Segment::circle(p2(0.0, 0.0), 10.0, Sense::Forward)];
    let l = lofted(&[at(0.0, square), at(40.0, circle)]);
    checked("loft", &l, Class::Solid);
    let corners = [(-20.0, -20.0), (20.0, -20.0), (20.0, 20.0), (-20.0, 20.0)];
    let rule = gauss(40);
    let mut m = 0.0;
    for k in 0..4 {
        let (a, b) = (corners[k], corners[(k + 1) % 4]);
        let a0 = -3.0 * FRAC_PI_4 + FRAC_PI_2 * k as f64;
        for &(t, w) in &rule {
            let s = (a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t);
            let ds = (b.0 - a.0, b.1 - a.1);
            let (c, dc) = conic(10.0, a0, a0 + FRAC_PI_2, t);
            m += w * 0.5 * (s.0 * dc.1 - s.1 * dc.0 + c.0 * ds.1 - c.1 * ds.0);
        }
    }
    let want = 40.0 * (1600.0 / 3.0 + 100.0 * PI / 3.0 + m / 6.0);
    near(
        want,
        35_080.725_116,
        1e-9,
        "the rule's integral against SolidCraft's oracle",
    );
    near(volume(&l), want, 1e-9, "loft");

    let disc = Region::new(
        vec![Segment::circle(p2(0.0, 0.0), 3.0, Sense::Forward)],
        vec![],
        Document::default().resolution(),
    )
    .unwrap();
    let pieces = [
        Piece::Line {
            from: Point3::ORIGIN,
            to: p3(0.0, 0.0, 30.0),
        },
        Piece::Arc {
            centre: p3(20.0, 0.0, 30.0),
            axis: UnitVec3::Y,
            start: p3(0.0, 0.0, 30.0),
            angle: FRAC_PI_2,
        },
        Piece::Line {
            from: p3(20.0, 0.0, 50.0),
            to: p3(50.0, 0.0, 50.0),
        },
    ];
    let t = swept(&disc, &level(0.0), &pieces).unwrap();
    checked("tube", &t, Class::Solid);
    near(volume(&t), PI * 9.0 * (60.0 + 10.0 * PI), 1e-9, "tube");
}

fn swept(profile: &Region, plane: &Frame, pieces: &[Piece]) -> Result<Brep, scx_make::MakeError> {
    let path = Path::new(pieces, Document::default().resolution()).unwrap();
    run(|cx| sweep(profile, plane, &path, &PathFrame::Shaped(Shape::PLAIN), cx)).map(|m| {
        crate::sweep_corner_beside_arc::assert_cut_flat(&path, &m.faces.warnings);
        m.body
    })
}

/// A counter-clockwise arc about `c` from `a` to `b`.
fn arc(c: (f64, f64), a: (f64, f64), b: (f64, f64)) -> Segment {
    Segment::arc(p2(c.0, c.1), p2(a.0, a.1), p2(b.0, b.1), Sense::Forward)
}

fn line(a: (f64, f64), b: (f64, f64)) -> Segment {
    Segment::line(p2(a.0, a.1), p2(b.0, b.1))
}

/// SolidCraft's `loft_pairs_a_point_with_the_middle_of_a_round_end` (#11849): a 25 x 15
/// rectangle ending in a point (two arcs meeting at (37, 7.5)) lofted 15 up to a 40.4 x 25
/// slot, both symmetric about y = 7.5: each slot vertex pairs with the corner it lines up with
/// and the point with the middle of the round end, so the loft is symmetric too (its centroid
/// on y = 7.5, which a twisted pairing moved to 7.363), with ten vertices, one the round end's
/// middle. The same the other way round.
#[test]
fn loft_pairs_a_point_with_the_middle_of_a_round_end() {
    let tip = (37.0, 7.5);
    let point = vec![
        line((0.0, 0.0), (25.0, 0.0)),
        arc((25.0, 13.35), (25.0, 0.0), tip),
        arc((25.0, 1.65), tip, (25.0, 15.0)),
        line((25.0, 15.0), (0.0, 15.0)),
        line((0.0, 15.0), (0.0, 0.0)),
    ];
    let x = 35.4;
    let slot = vec![
        line((-5.0, 20.0), (-5.0, -5.0)),
        line((-5.0, -5.0), (x, -5.0)),
        arc((x, 7.5), (x, -5.0), (x, 20.0)),
        line((x, 20.0), (-5.0, 20.0)),
    ];
    let secs = [at(0.0, point.clone()), at(15.0, slot.clone())];
    let body = lofted(&secs);
    checked("point to slot", &body, Class::Solid);
    let c = centroid(&body);
    assert!((c.y - 7.5).abs() < 1e-6, "centre of mass y {}", c.y);
    assert!(
        body.vertices()
            .any(|v| v.point().distance(p3(x + 12.5, 7.5, 15.0)) < 1e-6),
        "the round end splits at its middle"
    );
    assert_eq!(body.vertices().count(), 10);
    let back = lofted(&[at(0.0, slot), at(15.0, point)]);
    let c = centroid(&back);
    assert!(
        (c.y - 7.5).abs() < 1e-6,
        "reversed: centre of mass y {}",
        c.y
    );
}

/// Two hood profiles (a thin band with a hooked lip at each end) on the planes x = 29 and
/// x = 50: 17 and 18 vertices, and each has a vertex the other lacks.
const HOOD_A: [(f64, f64); 17] = [
    (22.275732672046672, 42.4194875370215),
    (24.15373450104431, 42.5852135407361),
    (24.15373450104431, 46.40321410660799),
    (13.601185077757782, 48.265425651573544),
    (-7.956143139645345, 49.24551439515723),
    (-11.252079715296125, 48.4718337596306),
    (-18.555464567800477, 45.80523471830436),
    (-18.50202907367915, 43.007831671402265),
    (-17.2, 42.906809746055835),
    (-17.2, 41.46),
    (-18.723959594727756, 41.251188115959096),
    (-22.8, 41.251188115959096),
    (-22.8, 52.6),
    (27.600000000000005, 52.6),
    (27.600000000000005, 40.800000000000004),
    (24.1, 40.800000000000004),
    (22.31070331305888, 40.957898711557526),
];

/// The second hood profile ([`HOOD_A`]).
const HOOD_B: [(f64, f64); 18] = [
    (-22.8, 41.251188115959096),
    (-22.8, 52.6),
    (27.600000000000005, 52.6),
    (27.600000000000005, 40.800000000000004),
    (27.600000000000005, 38.0),
    (24.0, 38.0),
    (22.405477280919964, 38.20705014188878),
    (22.405477280919964, 39.550000000000004),
    (24.924192673472707, 39.772267172447684),
    (24.924192673472707, 42.84813511542108),
    (15.250770475114546, 45.97354789328374),
    (-9.315605172301247, 47.10818298471791),
    (-19.42968353817282, 42.3110290048853),
    (-19.42968353817282, 40.25972628736644),
    (-17.525020629683333, 40.10220901755372),
    (-17.525020629683333, 38.64960388282376),
    (-19.327507117348198, 38.51668382378396),
    (-22.398563727493077, 38.51668382378396),
];

/// A hood profile on the plane x = `x` (sketch x along y, sketch y along z).
fn hood(x: f64, points: &[(f64, f64)]) -> Section {
    Section::new(
        Frame::new(p3(x, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap(),
        polygon(points),
    )
}

fn hood_at(x: f64, p: (f64, f64)) -> Point3 {
    p3(x, p.0, p.1)
}

/// The segments' starts of a matched section, in its frame's coordinates.
fn starts(m: &MatchedSection) -> Vec<Point2> {
    m.segments.iter().map(Segment::start).collect()
}

/// SolidCraft's `loft_pairs_the_corners_of_two_profiles_that_each_have_a_vertex_the_other_lacks`:
/// each corner pairs with the corner it lines up with and each of the three lone vertices (the
/// second profile's on its right and left sides, the first's on its arch) splits the other
/// profile's side where it lands: 19 vertices in each section. The second profile's point on
/// its left side joins a point of the first's left side (y = -22.8, between its corners); the
/// first's arch vertex joins a point of the second's arch between the corners either side. The
/// sections the other way round build a body of the same volume.
#[test]
fn loft_pairs_the_corners_of_two_profiles_that_each_have_a_vertex_the_other_lacks() {
    let secs = [hood(29.0, &HOOD_A), hood(50.0, &HOOD_B)];
    let m = matched(&secs);
    let counts: Vec<usize> = m.iter().map(|s| s.segments.len()).collect();
    assert_eq!(counts, [19, 19], "19 vertices in each section");
    let body = lofted(&secs);
    checked("hood", &body, Class::Solid);
    let pairs = [
        (0, 7),
        (1, 8),
        (2, 9),
        (3, 10),
        (4, 11),
        (6, 12),
        (7, 13),
        (8, 14),
        (9, 15),
        (10, 16),
        (11, 17),
        (12, 1),
        (13, 2),
        (14, 4),
        (15, 5),
        (16, 6),
    ];
    for (i, j) in pairs {
        assert!(
            joins(&body, hood_at(29.0, HOOD_A[i]), hood_at(50.0, HOOD_B[j])),
            "{:?} joins {:?}",
            HOOD_A[i],
            HOOD_B[j]
        );
    }
    let ends = joined_to(&body, hood_at(50.0, HOOD_B[0]), 29.0);
    assert!(
        ends.len() == 1
            && ends
                .iter()
                .all(|q| (q.y + 22.8).abs() < 1e-9 && q.z > 41.25 && q.z < 52.6),
        "{:?} joins {ends:?}",
        HOOD_B[0]
    );
    // the second profile's point on its right side pairs with a point of the first's right side
    let lone = p2(HOOD_B[3].0, HOOD_B[3].1);
    let at = starts(&m[1])
        .iter()
        .position(|s| s.distance(lone) < 1e-9)
        .unwrap();
    let partner = starts(&m[0])[at];
    assert!(
        (partner.x - 27.6).abs() < 1e-9 && partner.y > 40.8 && partner.y < 52.6,
        "the right side's point pairs with {partner:?}"
    );
    let ends = joined_to(&body, hood_at(29.0, HOOD_A[5]), 50.0);
    let (p, q) = (HOOD_B[11], HOOD_B[12]);
    let (dx, dy) = (q.0 - p.0, q.1 - p.1);
    assert_eq!(ends.len(), 1, "{ends:?}");
    for e in &ends {
        let (rx, ry) = (e.y - p.0, e.z - p.1);
        let along = (rx * dx + ry * dy) / (dx * dx + dy * dy);
        assert!(
            (rx * dy - ry * dx).abs() < 1e-9 * (dx * dx + dy * dy) && along > 0.0 && along < 1.0,
            "the arch vertex joins {e:?}"
        );
    }
    let back = lofted(&[secs[1].clone(), secs[0].clone()]);
    near(volume(&back), volume(&body), 1e-9, "either way round");
}

/// SolidCraft's `loft_through_three_sections_pairs_each_with_the_next`: the first hood
/// profile, the second, then the first again: the middle one gains the vertex only the outer
/// ones have and all three get the same 19 vertices, the outer two cut alike; vertex for vertex
/// the middle section's are the second profile's corners where the outer ones have the
/// first's; and the loft is symmetric about the middle section's plane (centroid at x = 50).
#[test]
fn loft_through_three_sections_pairs_each_with_the_next() {
    let secs = [
        hood(29.0, &HOOD_A),
        hood(50.0, &HOOD_B),
        hood(71.0, &HOOD_A),
    ];
    let m = matched(&secs);
    let counts: Vec<usize> = m.iter().map(|s| s.segments.len()).collect();
    assert_eq!(counts, [19, 19, 19]);
    let (first, middle, last) = (starts(&m[0]), starts(&m[1]), starts(&m[2]));
    for (a, b) in first.iter().zip(&last) {
        assert!(a.distance(*b) < 1e-9, "{a:?} vs {b:?}");
    }
    for (i, j) in [(15, 5), (10, 16), (14, 4)] {
        let a = p2(HOOD_A[i].0, HOOD_A[i].1);
        let k = first.iter().position(|s| s.distance(a) < 1e-9).unwrap();
        assert!(
            middle[k].distance(p2(HOOD_B[j].0, HOOD_B[j].1)) < 1e-9,
            "{a:?} pairs with {:?}",
            middle[k]
        );
    }
    let body = lofted(&secs);
    checked("three hoods", &body, Class::Solid);
    let c = centroid(&body);
    assert!((c.x - 50.0).abs() < 1e-6, "centre of mass {c:?}");
}

/// SolidCraft's `loft_pairs_the_vertices_of_matching_non_convex_sections` (#881): a pleated band
/// lofted 90 up to a nearly flat one, both 18 vertices from (-26, 3), counter-clockwise and
/// mirror-symmetric about x = 0. Vertex to vertex it is near the prismoid
/// `h / 6 (A0 + 4 Amid + A1)` (twisted ruled walls measure a little under it, so 5e-3; a
/// pairing three vertices round twists it to 14 820, 17 % under) and symmetric (centroid on
/// x = 0, which the twisted pairing moved to 5.3).
#[test]
fn loft_pairs_the_vertices_of_matching_non_convex_sections() {
    let bottom = [
        (-26.0, 3.0),
        (-24.76384, 3.0),
        (-16.0568, 14.97217),
        (-8.0, 4.90117),
        (0.0, 14.90117),
        (8.0, 4.90117),
        (16.0568, 14.97217),
        (24.76384, 3.0),
        (26.0, 3.0),
        (26.0, 0.0),
        (23.23616, 0.0),
        (15.9432, 10.02783),
        (8.0, 0.09883),
        (0.0, 10.09883),
        (-8.0, 0.09883),
        (-15.9432, 10.02783),
        (-23.23616, 0.0),
        (-26.0, 0.0),
    ];
    let top = [
        (-26.0, 3.0),
        (-24.02812, 3.0),
        (-16.0, 3.30105),
        (-8.0, 3.00105),
        (0.0, 3.30105),
        (8.0, 3.00105),
        (16.0, 3.30105),
        (24.02812, 3.0),
        (26.0, 3.0),
        (26.0, 0.0),
        (23.97188, 0.0),
        (16.0, 0.29895),
        (8.0, -0.00105),
        (0.0, 0.29895),
        (-8.0, -0.00105),
        (-16.0, 0.29895),
        (-23.97188, 0.0),
        (-26.0, 0.0),
    ];
    let area = |p: &[(f64, f64)]| {
        (0..p.len())
            .map(|i| {
                let (a, b) = (p[i], p[(i + 1) % p.len()]);
                a.0 * b.1 - b.0 * a.1
            })
            .sum::<f64>()
            .abs()
            / 2.0
    };
    let mid: Vec<(f64, f64)> = bottom
        .iter()
        .zip(&top)
        .map(|(a, b)| ((a.0 + b.0) / 2.0, (a.1 + b.1) / 2.0))
        .collect();
    let want = 90.0 / 6.0 * (area(&bottom) + 4.0 * area(&mid) + area(&top));
    let body = lofted(&[at(0.0, polygon(&bottom)), at(90.0, polygon(&top))]);
    checked("pleats", &body, Class::Solid);
    near(volume(&body), want, 5e-3, "prismoid");
    let c = centroid(&body);
    assert!(c.x.abs() < 1e-6, "centre of mass x {}", c.x);
}

/// SolidCraft's `loft_rectangle_to_circle_pairs_each_span_on_its_own_parameter` (#19478): a
/// 112.24 x 148.34 rectangle lofted 100 up to a circle of radius 55.76. The rule between paired
/// vertices: each wall ruled, each span on its own parameter (a line's linear one, an arc's
/// rational Bezier one); the circle split at the corners' directions, its two 105.8 degree
/// arcs two conic spans each (the quarter-turn bound), split at their middles where the
/// x-sides' middles pair with them, the 74.2 degree arcs one span. The volume is that rule's
/// `h (A_S / 3 + A_C / 3 + M / 6)`, `M` by Gauss-Legendre here (SolidCraft's independent
/// figure 1 312 579.2213408777): the pin's piece-by-piece loft (no joins). Here a section
/// without joins is one with them all `false` (PF5353), as the app gives them: at the x-sides'
/// middles both sections are smooth, so the joint there is made tangent across them (each span's
/// parameter changed, the curves not) and the walls do not crease; the volume is the pin's app's
/// (`loft_with_rails_joined`, joins all `false`, 8bab5bcad1: 1 312 919.940017308, six faces),
/// above the rule's. Each corner's side edge runs straight to the circle's point in its
/// direction.
#[test]
fn loft_rectangle_to_circle_pairs_each_span_on_its_own_parameter() {
    rectangle_to_circle(false);
}

/// #19478 by solidcore's piece-by-piece skin ([`loft_piecewise`], the pin's
/// `smlib_sweeps::loft`, which SolidCraft's test calls): each span on its own parameter, the
/// rule's volume 1 312 579.2213408777 exactly as SolidCraft's figure, six faces (scx keeps
/// each x-side's two spans one wall, the same surface).
#[test]
fn piecewise_loft_rectangle_to_circle_pairs_each_span_on_its_own_parameter() {
    rectangle_to_circle(true);
}

/// The rectangle-to-circle loft of #19478, ordinary or `piecewise`, checked against the rule.
fn rectangle_to_circle(piecewise: bool) {
    let (hx, hy) = (56.12, 74.17);
    let rect = polygon(&[(hx, -hy), (hx, hy), (-hx, hy), (-hx, -hy)]);
    let r = 55.76;
    let sections = [
        at(0.0, rect),
        at(
            100.0,
            vec![Segment::circle(p2(0.0, 0.0), r, Sense::Forward)],
        ),
    ];
    let body = if piecewise {
        run(|cx| loft_piecewise(&sections, LoftRules::as_saved(), cx))
            .unwrap()
            .body
    } else {
        lofted(&sections)
    };
    checked("rectangle to circle", &body, Class::Solid);
    let c = hy.atan2(hx);
    // (line from, line to, arc from, arc to), counter-clockwise from the corner (hx, -hy)
    let spans = [
        ((hx, -hy), (hx, 0.0), -c, 0.0),
        ((hx, 0.0), (hx, hy), 0.0, c),
        ((hx, hy), (-hx, hy), c, PI - c),
        ((-hx, hy), (-hx, 0.0), PI - c, PI),
        ((-hx, 0.0), (-hx, -hy), PI, PI + c),
        ((-hx, -hy), (hx, -hy), PI + c, TAU - c),
    ];
    let mut m = 0.0;
    for (a, b, a0, a1) in spans {
        for &(t, w) in &gauss(40) {
            let s = (a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t);
            let ds = (b.0 - a.0, b.1 - a.1);
            let (q, dq) = conic(r, a0, a1, t);
            m += w * 0.5 * (s.0 * dq.1 - s.1 * dq.0 + q.0 * ds.1 - q.1 * ds.0);
        }
    }
    let want = 100.0 * (4.0 * hx * hy / 3.0 + PI * r * r / 3.0 + m / 6.0);
    near(
        want,
        1_312_579.221_340_877_7,
        1e-12,
        "the rule against SolidCraft's figure",
    );
    let got = volume(&body);
    if piecewise {
        near(got, want, 1e-9, "the rule's volume");
    } else {
        near(got, 1_312_919.940_017_308, 1e-9, "the pin's app's volume");
        assert!(got > want, "{got} above the rule's {want}");
    }
    let d = hx.hypot(hy);
    let (cx, cy) = (r * hx / d, r * hy / d);
    for (x, y, px, py) in [
        (hx, -hy, cx, -cy),
        (hx, hy, cx, cy),
        (-hx, hy, -cx, cy),
        (-hx, -hy, -cx, -cy),
    ] {
        assert!(
            joins(&body, p3(x, y, 0.0), p3(px, py, 100.0)),
            "({x}, {y}) joins its paired point"
        );
    }
    assert_eq!(body.faces().count(), 6);
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Segment> {
    polygon(&[(x0, y0), (x1, y0), (x1, y1), (x0, y1)])
}

fn box_solid(lo: Point3, hi: Point3) -> Brep {
    let f = Frame::new(lo, Vec3::Z, Vec3::X).unwrap();
    let size = [hi.x - lo.x, hi.y - lo.y, hi.z - lo.z].map(Length::from_mm);
    run(|cx| scx_make::block(&f, size, cx)).unwrap().body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    run(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// SolidCraft's `loft_section_order_gives_the_same_body`: a loft from a basin's whole outline
/// (10 up) down to a drain pad in a corner (1 up), cut from the 3 mm shell of a 100 x 60 x 30
/// box open at the top: both orders of the sections build the same body (equal volumes), cut
/// away the same material, valid, and join it to a bigger body. Reversed in z too (large below,
/// small above, one sketched on a plane facing down): the prismoid `h / 6 (A0 + 4 Amid + A1)`
/// whichever way round.
#[test]
fn loft_section_order_gives_the_same_body() {
    let big = at(10.0, rect(0.0, 0.0, 100.0, 60.0));
    let small = at(1.0, rect(80.0, 40.0, 90.0, 50.0));
    let basin = op(
        &box_solid(Point3::ORIGIN, p3(100.0, 60.0, 30.0)),
        &box_solid(p3(3.0, 3.0, 3.0), p3(97.0, 57.0, 31.0)),
        BooleanOp::Subtract,
    );
    let v0 = volume(&basin);
    let mut volumes = Vec::new();
    let mut removed = Vec::new();
    for secs in [[big.clone(), small.clone()], [small.clone(), big.clone()]] {
        let l = lofted(&secs);
        checked("drain loft", &l, Class::Solid);
        volumes.push(volume(&l));
        let c = op(&basin, &l, BooleanOp::Subtract);
        checked("cut basin", &c, Class::Solid);
        removed.push(v0 - volume(&c));
        let joined = op(&basin, &l, BooleanOp::Union);
        checked("joined basin", &joined, Class::Solid);
        assert!(volume(&joined) > v0);
    }
    near(volumes[0], volumes[1], 1e-12, "either order");
    near(removed[0], removed[1], 1e-9, "the same cut");
    assert!(removed[0] > 0.0, "{removed:?}");
    let down = |z: f64| Frame::new(p3(0.0, 0.0, z), -Vec3::Z, Vec3::Y).unwrap();
    let want = 20.0 / 6.0 * (6000.0 + 4.0 * 60.0 * 40.0 + 400.0);
    for secs in [
        vec![
            at(0.0, rect(0.0, 0.0, 100.0, 60.0)),
            at(20.0, rect(40.0, 20.0, 60.0, 40.0)),
        ],
        vec![
            Section::new(down(20.0), rect(20.0, 40.0, 40.0, 60.0)),
            at(0.0, rect(0.0, 0.0, 100.0, 60.0)),
        ],
    ] {
        let back: Vec<Section> = secs.iter().rev().cloned().collect();
        for b in [lofted(&secs), lofted(&back)] {
            near(volume(&b), want, 1e-9, "prismoid");
        }
    }
}

/// SolidCraft's `loft_splits_a_straight_side_at_a_point_only_the_other_section_has`: a 40 x 20
/// rectangle with a point in the middle of its left side lofted 30 up to one with a point in
/// the middle of its right side: each point splits the other's side, six vertices each, every
/// vertex runs straight up, and the loft is the 40 x 20 x 30 box.
#[test]
fn loft_splits_a_straight_side_at_a_point_only_the_other_section_has() {
    let left = polygon(&[
        (0.0, 0.0),
        (40.0, 0.0),
        (40.0, 20.0),
        (0.0, 20.0),
        (0.0, 10.0),
    ]);
    let right = polygon(&[
        (0.0, 0.0),
        (40.0, 0.0),
        (40.0, 10.0),
        (40.0, 20.0),
        (0.0, 20.0),
    ]);
    let secs = [at(0.0, left), at(30.0, right)];
    let m = matched(&secs);
    assert_eq!(m[0].segments.len(), 6);
    let (a, b) = (starts(&m[0]), starts(&m[1]));
    assert_eq!(a.len(), b.len());
    for (p, q) in a.iter().zip(&b) {
        assert!(
            p.distance(*q) < 1e-9,
            "each vertex runs straight up: {a:?} vs {b:?}"
        );
    }
    let body = lofted(&secs);
    checked("box", &body, Class::Solid);
    near(volume(&body), 24_000.0, 1e-9, "box");
    for (x, y) in [(0.0, 0.0), (40.0, 0.0), (40.0, 20.0), (0.0, 20.0)] {
        assert!(
            joins(&body, p3(x, y, 0.0), p3(x, y, 30.0)),
            "({x}, {y}) runs straight up"
        );
    }
}

/// A 40 x 0.001 strip whose bottom side is cut at the 8199 points `40 k / 8200` but those of
/// `missing`.
fn strip_cut_at(missing: &[usize]) -> Vec<Segment> {
    let mut pts = vec![(0.0, 0.0)];
    pts.extend(
        (1..8200)
            .filter(|k| !missing.contains(k))
            .map(|k| (40.0 * k as f64 / 8200.0, 0.0)),
    );
    pts.extend([(40.0, 0.0), (40.0, 0.001), (0.0, 0.001)]);
    polygon(&pts)
}

/// SolidCraft's `loft_through_sections_whose_match_is_past_the_skins_bound_builds`: two
/// sections of 8103 segments each, the strip cut at the same points but 100 that each leaves
/// out where the other has one (30 points apart): those 200 vertices do not pair, so the match
/// gives each section 8203 segments, and the loft is the strip's prism `40 0.001 10` (the
/// sections are the same strip) in its box.
#[test]
fn loft_through_sections_whose_match_is_past_the_skins_bound_builds() {
    let left: Vec<usize> = (0..100).map(|i| 50 + 80 * i).collect();
    let right: Vec<usize> = left.iter().map(|k| k + 30).collect();
    let secs = [at(0.0, strip_cut_at(&left)), at(10.0, strip_cut_at(&right))];
    let drawn = matched(&secs);
    let counts: Vec<usize> = drawn.iter().map(|s| s.segments.len()).collect();
    assert_eq!(
        counts,
        [8203, 8203],
        "the 200 lone vertices cut the other section"
    );
    // By its curves the strip has four sides.
    let new = Loft::new(LoftRules::for_new_loft());
    let whole = run(|cx| matched_sections(&secs, &new, &[], cx)).unwrap();
    let whole: Vec<usize> = whole.iter().map(|s| s.segments.len()).collect();
    assert_eq!(whole, [4, 4]);
    for rules in [LoftRules::as_saved(), LoftRules::for_new_loft()] {
        let body = run(|cx| loft(&secs, &Loft::new(rules), cx)).unwrap().body;
        near(volume(&body), 40.0 * 0.001 * 10.0, 1e-9, "strip prism");
        let (mut lo, mut hi) = (
            p3(f64::MAX, f64::MAX, f64::MAX),
            p3(f64::MIN, f64::MIN, f64::MIN),
        );
        for v in body.vertices() {
            let q = v.point();
            lo = p3(lo.x.min(q.x), lo.y.min(q.y), lo.z.min(q.z));
            hi = p3(hi.x.max(q.x), hi.y.max(q.y), hi.z.max(q.z));
        }
        assert!(
            lo.distance(Point3::ORIGIN) < 1e-9 && hi.distance(p3(40.0, 0.001, 10.0)) < 1e-9,
            "{lo:?} {hi:?}"
        );
    }
}

/// SolidCraft's `smooth_loft_through_three_sections`: squares 40, 20 and 40 wide at z = 0, 20
/// and 40, the middle pinched smoothly: the volume lies between the two frustums of the ruled
/// loft `2 20 (1600 + 400 + 800) / 3` and the 20-wide box; four sides and two caps, 12 edges,
/// none at the middle section. A circle, a square and a circle: valid and between the inner
/// cylinder `pi 8^2 30` and the outer box `24^2 30`.
#[test]
fn smooth_loft_through_three_sections() {
    let sq = |s: f64| polygon(&[(-s, -s), (s, -s), (s, s), (-s, s)]);
    let l = lofted(&[at(0.0, sq(20.0)), at(20.0, sq(10.0)), at(40.0, sq(20.0))]);
    checked("pinched", &l, Class::Solid);
    let v = volume(&l);
    let ruled = 2.0 * 20.0 * (1600.0 + 400.0 + 800.0) / 3.0;
    assert!(v < ruled && v > 40.0 * 400.0, "{v}");
    assert_eq!(l.faces().count(), 6);
    assert_eq!(l.edges().count(), 12);
    let c = lofted(&[
        at(
            0.0,
            vec![Segment::circle(p2(0.0, 0.0), 10.0, Sense::Forward)],
        ),
        at(15.0, sq(12.0)),
        at(
            30.0,
            vec![Segment::circle(p2(0.0, 0.0), 8.0, Sense::Forward)],
        ),
    ]);
    checked("circle square circle", &c, Class::Solid);
    let v = volume(&c);
    assert!(v > PI * 64.0 * 30.0 && v < 576.0 * 30.0, "{v}");
}

/// SolidCraft's `loft_sheet_walls_through_three_sections_share_their_seam` (`surfaces.rs`,
/// #14048): a sheet lofted through three open sections of two cubics each, meeting at x = 5 at
/// a height and with handles that change from plane to plane, is one sheet whose two walls
/// share their seam: two faces, seven edges, six vertices, six free edges (the rim). A box it
/// crosses, split by either wall, is two closed bodies whose volumes add up to the box.
#[test]
fn loft_sheet_walls_through_three_sections_share_their_seam() {
    let chain = |ends: f64, join: f64, left: f64, right: f64| {
        vec![
            Segment::cubic(
                p2(0.0, ends),
                p2(2.0, ends),
                p2(5.0 - left, join),
                p2(5.0, join),
            ),
            Segment::cubic(
                p2(5.0, join),
                p2(5.0 + right, join),
                p2(8.0, ends),
                p2(10.0, ends),
            ),
        ]
    };
    let secs = [
        at(0.0, chain(0.0, 0.0, 1.0, 1.0)),
        at(5.0, chain(1.0, 6.0, 3.0, 0.5)),
        at(10.0, chain(0.0, 2.0, 0.5, 2.5)),
    ];
    let sheet = run(|cx| loft_open(&secs, &[], cx)).unwrap().body;
    checked("sheet", &sheet, Class::Sheet);
    let edges = sheet.edges().count();
    assert_eq!(
        (sheet.faces().count(), edges, sheet.vertices().count()),
        (2, 7, 6),
        "the walls share one seam"
    );
    let free = sheet.edges().filter(|e| e.fins().count() == 1).count();
    assert_eq!(free, 6, "free edges: the sheet's rim only");
    let bx = box_solid(p3(1.0, -5.0, 1.0), p3(9.0, 10.0, 9.0));
    let doc = Document::default();
    for wall in sheet.faces() {
        let facing = wall.id();
        run(|cx| {
            let sides = split(
                &bx,
                &Tool::Sheet {
                    sheet: &sheet,
                    facing,
                },
                cx,
            )
            .unwrap();
            assert_eq!((sides.front.len(), sides.back.len()), (1, 1), "two parts");
            let mut total = 0.0;
            for r in sides.front.iter().chain(&sides.back) {
                let (part, _) = sides.done.body.part(&[*r], &doc).unwrap();
                let found = scx_check::check(&part, cx, Scope::Full).unwrap();
                assert!(found.is_clean() && found.class == Class::Solid, "{found:?}");
                assert_eq!(
                    part.faces().count(),
                    7,
                    "the box's five faces and two walls' pieces"
                );
                total += volume(&part);
            }
            near(total, 8.0 * 15.0 * 8.0, 1e-9, "the box");
        });
    }
}

/// SolidCraft's `sweep_round_a_sharp_corner_is_mitred`: a 2 x 2 square centred on an L of two
/// 10 mm lines, mitred at the corner: the area times the path's length, 80.
#[test]
fn sweep_round_a_sharp_corner_is_mitred() {
    let sq = Region::new(
        polygon(&[(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]),
        vec![],
        Document::default().resolution(),
    )
    .unwrap();
    let b = swept(
        &sq,
        &level(0.0),
        &[
            Piece::Line {
                from: Point3::ORIGIN,
                to: p3(0.0, 0.0, 10.0),
            },
            Piece::Line {
                from: p3(0.0, 0.0, 10.0),
                to: p3(10.0, 0.0, 10.0),
            },
        ],
    )
    .unwrap();
    checked("mitred", &b, Class::Solid);
    near(volume(&b), 80.0, 1e-9, "mitred");
}

fn disc(r: f64) -> Region {
    Region::new(
        vec![Segment::circle(p2(0.0, 0.0), r, Sense::Forward)],
        vec![],
        Document::default().resolution(),
    )
    .unwrap()
}

/// SolidCraft's `a_bend_as_tight_as_the_tube_sweeps_a_valid_solid`: a tube of diameter 10 bent
/// at radius 5: the inside of the bend is a horn torus pinched to a point, so the sweep does
/// not fold over itself: a valid solid of Pappus' volume, `pi r^2 (20 + 5 pi / 2 + 20)`.
#[test]
fn a_bend_as_tight_as_the_tube_sweeps_a_valid_solid() {
    let b = swept(
        &disc(5.0),
        &level(0.0),
        &[
            Piece::Line {
                from: Point3::ORIGIN,
                to: p3(0.0, 0.0, 20.0),
            },
            Piece::Arc {
                centre: p3(5.0, 0.0, 20.0),
                axis: UnitVec3::Y,
                start: p3(0.0, 0.0, 20.0),
                angle: FRAC_PI_2,
            },
            Piece::Line {
                from: p3(5.0, 0.0, 25.0),
                to: p3(25.0, 0.0, 25.0),
            },
        ],
    )
    .unwrap();
    checked("tight bend", &b, Class::Solid);
    near(
        volume(&b),
        PI * 25.0 * (40.0 + 2.5 * PI),
        1e-6,
        "tight bend",
    );
}

/// The full check finds nothing wrong, the body is a solid; what it leaves undecided is noted.
fn sound(what: &str, b: &Brep, undecided: &mut Vec<String>, failed: &mut Vec<String>) {
    let r = run(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    if !r.list.is_empty() || r.class != Class::Solid {
        failed.push(format!("{what}: {:?} {:?}", r.class, r.list));
    }
    if !r.undecided.is_empty() {
        undecided.push(format!("{what}: {:?}", r.undecided));
    }
}

/// The body, or the failure noted.
fn built(
    what: &str,
    b: Result<Brep, scx_make::MakeError>,
    failed: &mut Vec<String>,
) -> Option<Brep> {
    b.map_err(|e| failed.push(format!("{what}: {e:?}"))).ok()
}

/// The arc through three points.
fn arc3(a: Point3, mid: Point3, b: Point3) -> Piece {
    let (vb, vc) = (mid - a, b - a);
    let n = vb.cross(vc);
    let axis = n.normalized().unwrap();
    let centre = a + (n.cross(vb) * vc.dot(vc) + vc.cross(n) * vb.dot(vb)) * (0.5 / n.dot(n));
    let (u, v) = (a - centre, b - centre);
    let mut angle = u.cross(v).dot(*axis).atan2(u.dot(v));
    if angle <= 0.0 {
        angle += TAU;
    }
    Piece::Arc {
        centre,
        axis,
        start: a,
        angle,
    }
}

/// The plane square to `t` at `at` with its x axis `up x t`.
fn square_to(at: Point3, t: Vec3) -> Frame {
    let up = if t.dot(Vec3::Z).abs() < 0.9 * t.dot(t).sqrt() {
        Vec3::Z
    } else {
        Vec3::X
    };
    Frame::new(at, t, up.cross(t)).unwrap()
}

/// SolidCraft's case 1 path: a 3D arc followed by a line 2.4 degrees off its end tangent, its
/// length, and the two planes square to the arc's start it is swept from (two choices of their
/// x axis: `square`, `up x t`, and `turned`, the arc's axis x t).
fn arc_then_line() -> ([Piece; 2], f64, [(&'static str, Frame); 2]) {
    let path1 = [
        arc3(
            p3(100.0, 0.0, 0.0),
            p3(120.0, 20.0, 10.0),
            p3(100.0, 40.0, 30.0),
        ),
        Piece::Line {
            from: p3(100.0, 40.0, 30.0),
            to: p3(0.0, 40.0, 60.0),
        },
    ];
    let Piece::Arc {
        centre,
        axis,
        start,
        angle,
    } = path1[0]
    else {
        panic!("an arc")
    };
    let len = (start - centre).dot(start - centre).sqrt() * angle
        + (p3(0.0, 40.0, 60.0) - p3(100.0, 40.0, 30.0))
            .dot(p3(0.0, 40.0, 60.0) - p3(100.0, 40.0, 30.0))
            .sqrt();
    let t = axis.cross(start - centre);
    let planes = [
        ("square", square_to(start, t)),
        ("turned", Frame::new(start, t, axis.cross(t)).unwrap()),
    ];
    (path1, len, planes)
}

/// SolidCraft's `sweep_pipe_3d_corner_after_arc_builds_at_every_diameter` (#30355): a 3D arc
/// followed by a line 2.4 degrees off its end tangent, swept by discs of diameter 1 to 30 from
/// planes square to the arc's start (two choices of their x axis): valid, the volume `pi r^2 L`
/// (the small mitre takes on one side what it gives on the other) to the application's 1e-3.
/// (Case 2 is `a_pipe_round_a_corner_of_rounded_points_builds_at_every_diameter`.)
#[test]
#[ignore = "PF3093: the corner after a 3D arc leaves the full check undecided"]
fn sweep_pipe_3d_corner_after_arc_builds_at_every_diameter() {
    let (path1, len, planes) = arc_then_line();
    let (mut undecided, mut failed) = (Vec::new(), Vec::new());
    for (tag, plane) in planes {
        for d in [
            1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0, 24.0, 30.0,
        ] {
            let r = d * 0.5;
            let what = format!("case 1 [{tag}] d = {d}");
            let Some(b) = built(&what, swept(&disc(r), &plane, &path1), &mut failed) else {
                continue;
            };
            sound(&what, &b, &mut undecided, &mut failed);
            let (v, want) = (volume(&b), PI * r * r * len);
            if (v - want).abs() > 1e-3 * want {
                failed.push(format!("{what}: volume {v}, want {want}"));
            }
        }
    }
    assert!(
        failed.is_empty() && undecided.is_empty(),
        "{failed:#?}\nundecided: {undecided:#?}"
    );
}

/// PF3658: case 1 at diameter 1 builds from both planes, valid (the full check finds nothing
/// wrong; what it leaves undecided is PF3093's) at `pi r^2 L`. Since its runs are cut by their
/// leads (PF3572) the arc's run keeps its own sweep past the mitre on the corner's inner side,
/// where the line's cylinder crosses the arc's torus at a shallow angle; from the turned plane
/// the branch there crosses a knot line of each within the resolution of each other, and the
/// re-solve onto both lines converged at the gap's rounding without its gradient test closing
/// (the lines run 2.4 degrees apart): it refused the union, `Unresolved` at the hinge.
#[test]
fn the_corner_after_a_3d_arc_builds_at_diameter_1_from_both_planes() {
    let (path1, len, planes) = arc_then_line();
    let r = 0.5;
    for (tag, plane) in planes {
        let what = format!("[{tag}] d = 1");
        let b = swept(&disc(r), &plane, &path1).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let (mut undecided, mut failed) = (Vec::new(), Vec::new());
        sound(&what, &b, &mut undecided, &mut failed);
        assert!(failed.is_empty(), "{failed:#?}");
        let (v, want) = (volume(&b), PI * r * r * len);
        assert!(
            (v - want).abs() <= 1e-3 * want,
            "{what}: volume {v}, want {want}"
        );
    }
}

/// PF5102: case 1 at diameters 3 and 4 builds from both planes at `pi r^2 L`, each run's wall
/// and the mitre's pieces the same count of faces. The arc's end rim crosses the line run's end
/// ellipse at about 1.4e-5 rad near the middle of the stretch between the two points where they
/// touch; read on the line's cylinder by that middle alone, the whole rim was put on it though
/// it stands 1.39e-5 (d 3) and 2.51e-5 (turned d 4) off it, and the corner was refused
/// (`Nurbs`, `AfterFoot`). The full check finds nothing wrong; what it leaves undecided is
/// PF3093's.
#[test]
fn the_corner_after_a_3d_arc_builds_where_its_rims_cross_midway() {
    let (path1, len, planes) = arc_then_line();
    for (tag, plane) in planes {
        for d in [3.0, 4.0] {
            let r = 0.5 * d;
            let what = format!("[{tag}] d = {d}");
            let b = swept(&disc(r), &plane, &path1).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let (mut undecided, mut failed) = (Vec::new(), Vec::new());
            sound(&what, &b, &mut undecided, &mut failed);
            assert!(failed.is_empty(), "{failed:#?}");
            assert_eq!(b.faces().count(), 6, "{what}");
            let (v, want) = (volume(&b), PI * r * r * len);
            assert!(
                (v - want).abs() <= 1e-8 * want,
                "{what}: volume {v}, want {want}"
            );
        }
    }
}

/// The second path of SolidCraft's `sweep_pipe_3d_corner_after_arc_builds_at_every_diameter`
/// (#30355), each arc through the three points given there. They are rounded to 1e-3: the
/// first arc's centre is 1.6e-3 off (100, 0, 50) and it ends 2.3e-5 rad off square to the
/// next line, and the last arc is no quarter circle but one of radius 1046, 43 degrees off the
/// line before it.
fn rounded_corner_path() -> [Piece; 4] {
    [
        Piece::Line {
            from: Point3::ORIGIN,
            to: p3(100.0, 0.0, 0.0),
        },
        arc3(
            p3(100.0, 0.0, 0.0),
            p3(135.355, 0.0, 14.645),
            p3(150.0, 0.0, 50.0),
        ),
        Piece::Line {
            from: p3(150.0, 0.0, 50.0),
            to: p3(150.0, 80.0, 50.0),
        },
        arc3(
            p3(150.0, 80.0, 50.0),
            p3(150.0, 95.355, 64.645),
            p3(150.0, 130.0, 100.0),
        ),
    ]
}

/// The diameters of SolidCraft's test and the volume at each: the pin's body's (54472e42f5), which
/// an integral made without a kernel gives too at 58 to 70 (to 1e-9: `mitre_reach.rs` says how).
/// To each is added what the last corner, 43 degrees between a line and an arc, holds between the
/// plane halving it and the curve equally far from both, where its runs meet: in closed form
/// 0.014 at 40, 0.093 at 58 and 0.24 at 70 (PF11426).
/// At 80 the first corner's mitre plane reaches the path's first line, the corner keeps every
/// swept point (PF6806) and the volume is the swept tubes' union, integrated on a grid to about 2;
/// the pin gouges that line up to its cutter's end (1,647,740).
const ROUNDED_CORNER: [(f64, f64); 15] = [
    (40.0, 413_698.577_0),
    (44.0, 500_546.012_8),
    (46.0, 547_065.309_6),
    (48.0, 595_647.024_0),
    (50.0, 646_289.964_3),
    (51.0, 672_383.963_7),
    (52.0, 698_992.721_9),
    (54.0, 753_753.620_8),
    (56.0, 810_570.647_8),
    (58.0, 869_441.355_7),
    (60.0, 930_362.720_5),
    (62.0, 993_330.921_4),
    (64.0, 1_058_340.975_4),
    (70.0, 1_265_533.063_3),
    (80.0, 1_654_498.5),
];

/// Either side of where the first corner's mitre stops, by the same integrals: the rounded
/// bend's mitre plane passes the first line's pipe from 70.71232 on. Past it, the
/// mitred integral and, on the grid, what the mitre would take (1,460.8).
const ROUNDED_CORNER_TURN: [(f64, f64); 2] = [(70.7, 1_290_876.678_7), (70.73, 1_293_428.9)];

/// What the full check does not decide of [`rounded_corner_builds`]' bodies, by name: the
/// tubes' faces where they meet at a tangent corner (the bend, the next line, the last arc);
/// one face pair at 50 to 52, whose search reaches its own limit, and the loops of the last
/// corner's plane ledge at 40, 54, 56 and 70.73, whose halvings reach their limit; and,
/// at 80 alone, two pairs of the last corner that are not traced within the check's bar.
fn known_undecided(body: &Brep, d: f64, u: &Undecided) -> bool {
    let tube = |f: FaceId| {
        let face = body.face(f).unwrap();
        matches!(face.surface(), Surface::Torus(_) | Surface::Cylinder(_))
    };
    match *u {
        Undecided::FacesCross { a, b, ref why, .. } if tube(a) && tube(b) => match why {
            Why::TangentCorner { .. } => true,
            Why::AtAllowance => d >= 70.0,
            Why::Ceiling => (50.0..=52.0).contains(&d),
            _ => false,
        },
        // the ledge left on the last corner's mitre plane, between the line's pipe and the
        // last bend's: its two edges end in one vertex beside each other
        Undecided::LoopsCross { face, ref why, .. } => {
            matches!(body.face(face).unwrap().surface(), Surface::Plane(_))
                && matches!(why, Why::Ceiling)
                && [40.0, 54.0, 56.0, 70.73].contains(&d)
        }
        Undecided::SsiRefused {
            a, b, ref cause, ..
        } if tube(a) && tube(b) => d == 80.0 && matches!(cause, SsiError::Unresolved { .. }),
        _ => false,
    }
}

/// [`rounded_corner_path`] swept by discs of those diameters of [`ROUNDED_CORNER`] that
/// `asked` takes: each builds a solid of the volume there, the check finds nothing wrong, and it
/// leaves undecided only what [`known_undecided`] names, at most three entries.
fn rounded_corner_builds(asked: impl Fn(f64) -> bool) {
    let plane = square_to(Point3::ORIGIN, Vec3::X);
    let mut failed = Vec::new();
    let sizes = ROUNDED_CORNER.into_iter().chain(ROUNDED_CORNER_TURN);
    for (d, want) in sizes.filter(|(d, _)| asked(*d)) {
        let what = format!("d = {d}");
        let swept = swept(&disc(d * 0.5), &plane, &rounded_corner_path());
        let Some(b) = built(&what, swept, &mut failed) else {
            continue;
        };
        let r = run(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
        let lost = r.undecided.iter().filter(|u| !known_undecided(&b, d, u));
        let lost: Vec<_> = lost.collect();
        if !r.list.is_empty() || r.class != Class::Solid {
            failed.push(format!("{what}: {:?} {:?}", r.class, r.list));
        }
        if !lost.is_empty() || r.undecided.len() > 3 {
            failed.push(format!("{what}: undecided {:?}", r.undecided));
        }
        let v = volume(&b);
        // the grid's accuracy where every swept point is kept
        let rel = match d {
            80.0 => 5e-6,
            70.73 => 2e-6,
            _ => 1e-9,
        };
        if (v - want).abs() > want * rel {
            failed.push(format!("{what}: volume {v}, want {want}"));
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// Case 2 of SolidCraft's test at a refused size. The first arc's torus and the next line's
/// cylinder are of one radius and touch at the two points `d / 2` from where their centre lines
/// meet; at 56 to 64 and at 80 the touch was lost to rounding and the pair refused (`SsiPair`,
/// `Unresolved`; PF5102).
#[test]
fn a_pipe_round_a_corner_of_rounded_points_builds() {
    rounded_corner_builds(|d| d == 58.0);
}

/// Case 2 of SolidCraft's test at its every size, and either side of where its mitre stops.
#[test]
#[ignore = "slow: half a minute, the full check of seventeen bodies"]
fn a_pipe_round_a_corner_of_rounded_points_builds_at_every_diameter() {
    rounded_corner_builds(|_| true);
}

/// A line, a quarter arc of radius 50, a square corner, a line and a quarter arc, swept by
/// discs of diameter 40 to 80: valid, the volume an integral made without the kernel
/// (`mitre_reach.rs`): mitred to 70, every swept point at 80. The exact form of the first corner
/// of SolidCraft's case 2 (#30355), whose own points are [`rounded_corner_path`].
#[test]
fn a_pipe_round_a_square_corner_between_arcs_builds_at_every_diameter() {
    let (mut undecided, mut failed) = (Vec::new(), Vec::new());
    let path2 = [
        Piece::Line {
            from: Point3::ORIGIN,
            to: p3(100.0, 0.0, 0.0),
        },
        Piece::Arc {
            centre: p3(100.0, 0.0, 50.0),
            axis: -UnitVec3::Y,
            start: p3(100.0, 0.0, 0.0),
            angle: FRAC_PI_2,
        },
        Piece::Line {
            from: p3(150.0, 0.0, 50.0),
            to: p3(150.0, 80.0, 50.0),
        },
        Piece::Arc {
            centre: p3(150.0, 80.0, 100.0),
            axis: UnitVec3::X,
            start: p3(150.0, 80.0, 50.0),
            angle: FRAC_PI_2,
        },
    ];
    let plane = square_to(Point3::ORIGIN, Vec3::X);
    for (d, want) in [
        (40.0, 423_522.524),
        (44.0, 512_433.464),
        (46.0, 560_058.278),
        (48.0, 609_794.695),
        (50.0, 661_641.528),
        (51.0, 688_355.924),
        (52.0, 715_597.378),
        (54.0, 771_660.574),
        (56.0, 829_829.112),
        (58.0, 890_100.551),
        (60.0, 952_471.875),
        (62.0, 1_016_939.272),
        (64.0, 1_083_497.766),
        (70.0, 1_295_630.699),
        (80.0, 1_693_818.6),
    ] {
        let what = format!("case 2 d = {d}");
        let Some(b) = built(&what, swept(&disc(d * 0.5), &plane, &path2), &mut failed) else {
            continue;
        };
        sound(&what, &b, &mut undecided, &mut failed);
        let v = volume(&b);
        if (v - want).abs() > want * if d == 80.0 { 5e-6 } else { 1e-8 } {
            failed.push(format!("{what}: volume {v}, want {want}"));
        }
    }
    assert!(
        failed.is_empty() && undecided.is_empty(),
        "{failed:#?}\nundecided: {undecided:#?}"
    );
}
