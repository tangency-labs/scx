// Written for solidcorex. Apache-2.0.
// After solidcore at 08ddd4cd09: `solidcore-ops/tests/sweep.rs`
// (`smooth_sections_beside_a_cornered_one_are_matched_at_its_corners`) and the first part of
// `solidcore-sweep/src/sweep/loft_sections.rs`'s `connectors_the_match_shows_reproduce_it`; and the
// tests of drawn splines in `kernel/src/smlib_sweeps_tests.rs` and `loft_rails_tests.rs`.
// Changes: ported to scx's calls; volumes, closed forms, rails, points and open sections are new.
//! Lofts through sections that know which of their segments are one drawn curve (`PF123`,
//! [`Section::with_joins`]): the walls are the curves, up to where another section has a corner,
//! and meet tangentially where the sections do. Scaled copies of a section are held to the
//! frustum's closed form, others to the volume solidcore's matching, runs and skin give.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, FaceId};
use scx_check::Scope;
use scx_curve::Curve;
use scx_make::loft::{
    Loft, LoftEnd, LoftFaces, LoftRules, OpenSection, RunSection, Section, SectionPoint, SpaceEnds,
    SpaceSkin, loft, loft_open, loft_rails, loft_rails_space, loft_sheet, loft_to_point,
    open_space_curves, section_runs,
};
use scx_make::{Made, PatchSide, RailFit};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End, Param, interpolate, parameters};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_planar::Segment;
use scx_planar::spline::{Closure, fit_beziers};
use scx_surface::Surface;

type Q = [f64; 2];

const EGG: [Q; 6] = [
    [20.0, 0.0],
    [12.0, 14.0],
    [-6.0, 16.0],
    [-18.0, 3.0],
    [-10.0, -13.0],
    [9.0, -12.0],
];

fn pt(p: Q) -> Point2 {
    Point2::new(p[0], p[1])
}

/// The closed Catmull-Rom spline through the points, a cubic from each to the next: smooth, of
/// one curve.
fn spline(fit: &[Q]) -> Vec<Segment> {
    let n = fit.len();
    let at = |i: usize| pt(fit[i % n]);
    let slope = |i: usize| (at(i + 1) - at(i + n - 1)) / 6.0;
    (0..n)
        .map(|i| Segment::cubic(at(i), at(i) + slope(i), at(i + 1) - slope(i + 1), at(i + 1)))
        .collect()
}

fn polygon(p: &[Q]) -> Vec<Segment> {
    (0..p.len())
        .map(|i| Segment::line(pt(p[i]), pt(p[(i + 1) % p.len()])))
        .collect()
}

fn square(h: f64) -> Vec<Segment> {
    polygon(&[[-h, -h], [h, -h], [h, h], [-h, h]])
}

fn circle(r: f64) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)]
}

/// The points scaled, from the one at `first` on.
fn scaled(p: &[Q], by: f64, first: usize) -> Vec<Q> {
    let mut out: Vec<Q> = p.iter().map(|q| [q[0] * by, q[1] * by]).collect();
    out.rotate_left(first);
    out
}

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The segments at `z`, all one drawn curve.
fn drawn(z: f64, segments: Vec<Segment>) -> Section {
    let joins = vec![true; segments.len()];
    Section::new(level(z), segments).with_joins(joins)
}

/// The segments at `z`, each its own curve.
fn plain(z: f64, segments: Vec<Segment>) -> Section {
    Section::new(level(z), segments)
}

fn volume_of(b: &Brep) -> f64 {
    let tol = RelAccuracy::new(1e-11).unwrap();
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    volume(b, tol, &mut Scratch::new(), budget, stop)
        .unwrap()
        .value
}

#[track_caller]
fn near(got: f64, want: f64, tol: f64) {
    assert!((got - want).abs() <= tol * want, "{got} vs {want}");
}

/// The loft, which must check clean in `scope`.
#[track_caller]
fn made(sections: &[Section]) -> Made<LoftFaces> {
    let m = loft(
        sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    clean(&m.body);
    m
}

#[track_caller]
fn clean(b: &Brep) {
    let found =
        scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
}

fn skin_of(body: &Brep, f: FaceId) -> NurbsSurface<3> {
    match body.face(f).unwrap().surface() {
        Surface::Nurbs(n) => (**n).clone(),
        other => panic!("not a NURBS face: {other:?}"),
    }
}

/// A wall read for its normal: its piece of the skin, or the plane a flat wall is (WR-782),
/// whose normal is the same everywhere.
enum Wall {
    Skin(Box<NurbsSurface<3>>),
    Plane(Vec3),
}

fn wall_of(body: &Brep, f: FaceId) -> Wall {
    match body.face(f).unwrap().surface() {
        Surface::Nurbs(n) => Wall::Skin(Box::new((**n).clone())),
        Surface::Plane(p) => Wall::Plane(Vec3::from(p.frame().z())),
        other => panic!("a wall on {other:?}"),
    }
}

/// The height and the angle (degrees) between the walls at 21 places up every edge between
/// neighbours of `walls`, which go round. The walls share their parameter across the
/// sections; a plane wall's normal is its plane's, and the height is read on the skin beside
/// it (0 between two planes).
fn creases(body: &Brep, walls: &[FaceId]) -> Vec<(f64, f64)> {
    let mut out = Vec::new();
    for (k, &f) in walls.iter().enumerate() {
        let (a, b) = (
            wall_of(body, f),
            wall_of(body, walls[(k + 1) % walls.len()]),
        );
        let ends = |s: &NurbsSurface<3>, axis| {
            let k = s.knots(axis);
            (k[0], k[k.len() - 1])
        };
        // The height and normal of `w` at its start in `u` (or its end, `last`), at `v`.
        let normal = |w: &Wall, last: bool, v: f64| match w {
            Wall::Skin(s) => {
                let (u, side) = if last {
                    (ends(s, ParamAxis::U).1, Approach::Below)
                } else {
                    (ends(s, ParamAxis::U).0, Approach::Above)
                };
                let j = s.jet::<1>([u, v], [side, Approach::Below]).unwrap();
                let d = |i, k| Vec3::from_array(j.get(i, k).unwrap());
                (Some(j.get(0, 0).unwrap()[2]), d(1, 0).cross(d(0, 1)))
            }
            Wall::Plane(n) => (None, *n),
        };
        let up = match (&a, &b) {
            (Wall::Skin(s), _) | (_, Wall::Skin(s)) => ends(s, ParamAxis::V),
            _ => (0.0, 0.0),
        };
        for i in 0..=20 {
            let v = up.0 + (up.1 - up.0) * f64::from(i) / 20.0;
            let (za, p) = normal(&a, true, v);
            let (zb, q) = normal(&b, false, v);
            let z = za.or(zb).unwrap_or(0.0);
            out.push((z, fmath::atan2(p.cross(q).length(), p.dot(q)).to_degrees()));
        }
    }
    out
}

/// A spline and its smaller copy are one wall, a frustum: from any start of either, and drawn
/// either way round.
#[test]
fn a_spline_and_its_copy_are_one_smooth_wall() {
    let area = enclosed(&spline(&EGG));
    for (from, first) in [(0, 0), (0, 2), (3, 0), (5, 1)] {
        let mut other = spline(&scaled(&EGG, 0.5, first));
        if from == 5 {
            other = other.iter().rev().map(Segment::reversed).collect();
        }
        let m = made(&[
            drawn(0.0, spline(&scaled(&EGG, 1.0, from))),
            drawn(10.0, other),
        ]);
        assert_eq!(m.faces.walls.len(), 1);
        near(volume_of(&m.body), area * 10.0 * 1.75 / 3.0, 1e-12);
    }
}

/// A slender closed curve, 200 long and 2 wide, of four cubics joined tangentially, after an
/// ellipse's quarters: its tips turn at a radius near 0.0102 mm, a thousand times the zone.
fn slender() -> Vec<Segment> {
    let (a, b, k) = (100.0, 1.0, 0.5523);
    let c = |p: [Q; 4]| Segment::cubic(pt(p[0]), pt(p[1]), pt(p[2]), pt(p[3]));
    vec![
        c([[a, 0.0], [a, k * b], [k * a, b], [0.0, b]]),
        c([[0.0, b], [-k * a, b], [-a, k * b], [-a, 0.0]]),
        c([[-a, 0.0], [-a, -k * b], [-k * a, -b], [0.0, -b]]),
        c([[0.0, -b], [k * a, -b], [a, -k * b], [a, 0.0]]),
    ]
}

/// PF3602 (a fin's airfoil, its blunt trailing edge turning at 0.0101 mm): a closed run is
/// one curve over one unit of parameter, and test 14 reads its radius against a ten-thousandth
/// of its control box over its parameter length, here 0.02 mm, so the rows failed it for a
/// shape that is fine. They are written over their length, the heal's rule decided by the
/// maker, and check clean with the prism's volume.
#[test]
fn a_slender_section_with_tight_tips_is_lofted_clean() {
    let m = made(&[drawn(0.0, slender()), drawn(10.0, slender())]);
    assert_eq!(m.faces.walls.len(), 1);
    near(volume_of(&m.body), enclosed(&slender()) * 10.0, 1e-11);
}

/// The area the cubics enclose: Green's integral, of degree 5, by Gauss's rule of 3 points.
fn enclosed(segments: &[Segment]) -> f64 {
    let x = 0.6_f64.sqrt() / 2.0;
    let of = |s: &Segment, t: f64| {
        let (p, d) = (s.point_at(t), s.derivative_at(t));
        (p.x * d.y - p.y * d.x) / 2.0
    };
    segments
        .iter()
        .map(|s| (5.0 * (of(s, 0.5 - x) + of(s, 0.5 + x)) + 8.0 * of(s, 0.5)) / 18.0)
        .sum()
}

/// Sections whose runs are walls up to the corners of another, with the number of walls and the
/// volume of solidcore's loft through its matching and runs.
#[test]
fn smooth_sections_are_cut_at_the_corners_of_the_others() {
    let triangle = [[-12.0, -8.0], [13.0, -9.0], [1.0, 14.0]];
    let egg = |z, first| drawn(z, spline(&scaled(&EGG, 1.0, first)));
    let cases = [
        (
            vec![egg(0.0, 0), plain(10.0, circle(12.0))],
            1,
            6735.992794840397,
        ),
        (
            vec![egg(0.0, 0), plain(20.0, square(10.0))],
            4,
            12933.250941163235,
        ),
        (
            vec![egg(0.0, 0), plain(20.0, polygon(&triangle))],
            3,
            11655.22390832347,
        ),
        (
            vec![plain(0.0, square(10.0)), egg(10.0, 0), egg(25.0, 4)],
            4,
            21851.132351112683,
        ),
    ];
    for (sections, walls, want) in cases {
        let m = made(&sections);
        assert_eq!(m.faces.walls.len(), walls);
        near(volume_of(&m.body), want, 1e-9);
    }
}

/// A circle, a spline and a square. The sections' weights differ, so solidcore's skin, whose
/// 15526.5237 is for this place alone, depends on where the loft stands
/// (`bug:loft-shape-depends-on-place`); this one does not.
#[test]
fn runs_of_other_weights_are_the_same_wherever_they_stand() {
    for z in [0.0, 100.0] {
        let sections = [
            plain(z, circle(14.0)),
            drawn(z + 10.0, spline(&EGG)),
            plain(z + 20.0, square(10.0)),
        ];
        let m = made(&sections);
        assert_eq!(m.faces.walls.len(), 4);
        near(volume_of(&m.body), 15526.540463342457, 1e-9);
    }
}

/// Three sections: solidcore's circle and spline beside a square, the spline's tangents turned and
/// its speeds uneven at the corners. Where the sections are smooth the walls have no crease, at the
/// square its own 90 degrees; ruled, none anywhere between the smooth ones.
#[test]
fn smooth_sections_beside_a_cornered_one_are_matched_at_its_corners() {
    let joints = [[10.0, -10.0], [10.0, 10.0], [-10.0, 10.0], [-10.0, -10.0]];
    let apexes = [[20.0, 0.0], [0.0, 20.0], [-20.0, 0.0], [0.0, -20.0]];
    let (out, back) = ([3.0, 14.0, 4.0, 12.0], [12.0, 4.0, 13.0, 5.0]);
    let curve = |points: &[Q], z: f64, w: Option<f64>| {
        let d = points.len() - 1;
        let mut knots = vec![0.0; d + 1];
        knots.extend(vec![1.0; d + 1]);
        NurbsCurve::new(
            KnotVector::new(d, knots).unwrap(),
            points.iter().map(|p| [p[0], p[1], z]).collect(),
            w.map(|w| vec![1.0, w, 1.0]),
        )
        .unwrap()
    };
    let tangent = |k: usize| {
        let phi = (75.0 + 90.0 * k as f64).to_radians();
        [fmath::cos(phi), fmath::sin(phi)]
    };
    let around = |piece: &dyn Fn(usize, Q, Q) -> NurbsCurve<3>| RunSection {
        pieces: (0..4)
            .map(|k| piece(k, joints[k], joints[(k + 1) % 4]))
            .collect(),
        joins: vec![false; 4],
    };
    let sections = [
        around(&|k, a, b| curve(&[a, apexes[k], b], 0.0, Some(FRAC_1_SQRT_2))),
        around(&|k, a, b| {
            let (ta, tb) = (tangent(k), tangent((k + 1) % 4));
            let p = [a[0] + out[k] * ta[0], a[1] + out[k] * ta[1]];
            let q = [b[0] - back[k] * tb[0], b[1] - back[k] * tb[1]];
            curve(&[a, p, q, b], 10.0, None)
        }),
        around(&|_, a, b| curve(&[a, b], 20.0, None)),
    ];
    let runs = section_runs(&sections, true, 1e-6).unwrap();
    let sides: Vec<Vec<PatchSide>> = runs
        .into_iter()
        .map(|s| {
            s.into_iter()
                .map(|r| {
                    let k = r.curve.knots();
                    let on = Extent1d::new(k[0], k[k.len() - 1]).unwrap();
                    PatchSide::new(Curve::Nurbs(r.curve.into()), on)
                })
                .collect()
        })
        .collect();
    for degree in [1, 2] {
        let m = loft_sheet(
            &sides,
            degree,
            [scx_make::loft::Leave::default(); 2],
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap();
        clean(&m.body);
        let walls: Vec<FaceId> = m.faces.faces.iter().map(|f| f.face).collect();
        // Ruled, a column is two faces, one above the other.
        let rows = if degree == 1 { 2 } else { 1 };
        assert_eq!(walls.len(), 4 * rows);
        let round = |row| {
            let walls: Vec<FaceId> = walls.iter().copied().skip(row).step_by(rows).collect();
            creases(&m.body, &walls)
        };
        let (mut smooth, mut corner) = (0, 0);
        for (z, angle) in (0..rows).flat_map(round) {
            if z.abs() < 1e-7 || (z - 10.0).abs() < 1e-7 {
                smooth += 1;
                assert!(angle < 1e-6, "degree {degree}: {angle} at z = {z}");
            } else if (z - 20.0).abs() < 1e-7 {
                corner += 1;
                assert!((angle - 90.0).abs() < 1e-6, "degree {degree}: {angle}");
            } else if degree == 1 && z < 10.0 {
                assert!(angle < 1e-6, "ruled: {angle} at z = {z}");
            }
        }
        assert!(smooth > 0 && corner > 0);
    }
}

/// A rectangle and a spline of five spans are four walls, cut at the rectangle's corners alone.
#[test]
fn a_rectangle_and_a_spline_are_matched_at_the_rectangles_corners() {
    let rect = polygon(&[[-30.0, -15.0], [30.0, -15.0], [30.0, 15.0], [-30.0, 15.0]]);
    let fit = [
        [-3.5, 31.5],
        [41.5, 16.5],
        [-13.9, -26.5],
        [-10.7, 0.0],
        [-30.0, 20.0],
    ];
    let m = made(&[plain(0.0, rect), drawn(40.0, spline(&fit))]);
    near(volume_of(&m.body), 82351.63190410068, 1e-9);
    let base: Vec<Point3> = m
        .faces
        .walls
        .iter()
        .map(|&f| {
            let s = skin_of(&m.body, f);
            let at = [s.knots(ParamAxis::U)[0], s.knots(ParamAxis::V)[0]];
            Point3::from_array(s.point(at, [Approach::Above; 2]).unwrap())
        })
        .collect();
    assert_eq!(base.len(), 4);
    for p in base {
        let off = Vec3::new(p.x.abs() - 30.0, p.y.abs() - 15.0, p.z).length();
        assert!(off < 1e-9, "{p:?}");
    }
}

/// A rounded rectangle.
fn rounded(a: f64, b: f64, r: f64) -> Vec<Segment> {
    let (x, y) = (a - r, b - r);
    let turn = |c: Q, from: Q, to: Q| Segment::Arc {
        centre: pt(c),
        start: pt(from),
        end: pt(to),
        sense: Sense::Forward,
    };
    vec![
        Segment::line(pt([-x, -b]), pt([x, -b])),
        turn([x, -y], [x, -b], [a, -y]),
        Segment::line(pt([a, -y]), pt([a, y])),
        turn([x, y], [a, y], [x, b]),
        Segment::line(pt([x, b]), pt([-x, b])),
        turn([-x, y], [-x, b], [-a, y]),
        Segment::line(pt([-a, y]), pt([-a, -y])),
        turn([-x, -y], [-a, -y], [-x, -b]),
    ]
}

/// Rounded rectangles of other radii, each side and arc its own curve: eight walls without a
/// crease between any two, at any height.
#[test]
fn the_walls_of_rounded_rectangles_meet_tangentially() {
    let (low, high) = (rounded(20.0, 12.0, 3.0), rounded(16.0, 10.0, 6.0));
    let known = |z, s: &[Segment]| plain(z, s.to_vec()).with_joins(Vec::new());
    let m = made(&[known(0.0, &low), known(15.0, &high)]);
    assert_eq!(m.faces.walls.len(), 8);
    near(volume_of(&m.body), 11648.16789625202, 1e-9);
    let worst = creases(&m.body, &m.faces.walls)
        .iter()
        .fold(0.0, |w: f64, c| w.max(c.1));
    assert!(worst < 1e-6, "{worst}");
}

/// A joint of one drawn curve with a corner in it is a corner of the section.
#[test]
fn a_corner_inside_one_drawn_curve_is_kept() {
    let m = made(&[drawn(0.0, square(5.0)), drawn(9.0, square(2.0))]);
    assert_eq!(m.faces.walls.len(), 4);
    near(volume_of(&m.body), 9.0 * (100.0 + 16.0 + 40.0) / 3.0, 1e-12);
}

/// Circles alone, known as drawn curves, are the frustum they are without.
#[test]
fn circles_alone_are_one_wall() {
    let m = made(&[drawn(0.0, circle(10.0)), drawn(10.0, circle(7.0))]);
    assert_eq!(m.faces.walls.len(), 1);
    near(volume_of(&m.body), PI * 10.0 * 219.0 / 3.0, 1e-11);
}

/// A section of one run lofts to a point as a cone over it does: a third of its prism.
#[test]
fn a_spline_lofts_to_a_point() {
    let egg = drawn(0.0, spline(&EGG));
    let apex = Point3::new(1.0, 2.0, 12.0);
    let m = loft_to_point(
        &[egg],
        apex,
        LoftEnd::Free,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    clean(&m.body);
    assert_eq!(m.faces.walls.len(), 1);
    near(volume_of(&m.body), enclosed(&spline(&EGG)) * 4.0, 1e-12);
}

/// Straight rails along the rulings of a frustum change nothing, wherever they meet the spline's
/// run.
#[test]
fn rails_meet_sections_on_their_runs() {
    let sections = [
        drawn(0.0, spline(&EGG)),
        drawn(10.0, spline(&scaled(&EGG, 0.5, 2))),
    ];
    let ruling = |i: usize, t: f64| {
        let p = spline(&EGG)[i].point_at(t);
        let points = vec![[p.x, p.y, 0.0], [p.x / 2.0, p.y / 2.0, 10.0]];
        NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            points,
            None,
        )
        .unwrap()
    };
    let want = enclosed(&spline(&EGG)) * 10.0 * 1.75 / 3.0;
    for rails in [vec![ruling(1, 0.3)], vec![ruling(0, 0.6), ruling(3, 0.4)]] {
        let m = loft_rails(
            &sections,
            &Loft::new(LoftRules::as_saved()),
            &rails,
            RailFit::Scale,
            Accuracy::new(Length::from_mm(1e-3)).unwrap(),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap();
        clean(&m.body);
        assert_eq!(m.faces.walls.len(), 1);
        near(volume_of(&m.body), want, 1e-9);
    }
}

/// Open sections by the runs of their drawn curves: a wall for the two halves of one line, drawn
/// against each other in the two sections, and one for the line past the corner.
#[test]
fn open_sections_are_matched_by_their_runs() {
    let chain = |z: f64, p: &[Q], joins: Vec<bool>| {
        let sides = p.windows(2).map(|w| Segment::line(pt(w[0]), pt(w[1])));
        Section::new(level(z), sides.collect::<Vec<_>>()).with_joins(joins)
    };
    let low = chain(
        0.0,
        &[[0.0, 0.0], [4.0, 0.0], [10.0, 0.0], [10.0, 5.0]],
        vec![false, true, false],
    );
    let high = chain(
        6.0,
        &[[10.0, 5.0], [10.0, 0.0], [5.0, 0.0], [0.0, 0.0]],
        vec![false, false, true],
    );
    let m = loft_open(
        &[low, high],
        &[],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    clean(&m.body);
    let sources: Vec<Vec<(usize, usize)>> = m
        .faces
        .faces
        .iter()
        .map(|f| f.sources.iter().map(|s| (s.section, s.curve)).collect())
        .collect();
    assert_eq!(
        sources,
        [vec![(0, 0), (0, 1), (1, 1), (1, 2)], vec![(0, 2), (1, 0)]]
    );
}

const ROUND: [Q; 12] = [
    [0.0, 5.0],
    [7.5, 7.009618943],
    [12.990381057, 12.5],
    [15.0, 20.0],
    [12.990381057, 27.5],
    [7.5, 32.990381057],
    [0.0, 35.0],
    [-7.5, 32.990381057],
    [-12.990381057, 27.5],
    [-15.0, 20.0],
    [-12.990381057, 12.5],
    [-7.5, 7.009618943],
];
const OVAL: [Q; 12] = [
    [0.0, 2.0],
    [10.0, 4.411542732],
    [17.320508076, 11.0],
    [20.0, 20.0],
    [17.320508076, 29.0],
    [10.0, 35.588457268],
    [0.0, 38.0],
    [-10.0, 35.588457268],
    [-17.320508076, 29.0],
    [-20.0, 20.0],
    [-17.320508076, 11.0],
    [-10.0, 4.411542732],
];

/// The closed fit spline through the points, from the one at `first` on.
fn fitted(p: &[Q], first: usize) -> Vec<Segment> {
    let points: Vec<Point2> = scaled(p, 1.0, first).into_iter().map(pt).collect();
    let round: Vec<Point2> = points.iter().chain(points.first()).copied().collect();
    let spans = fit_beziers(&round, Closure::Closed).unwrap();
    cubics(spans.iter().map(|c| c.map(|p| [p.x, p.y])))
}

fn cubics(spans: impl Iterator<Item = [Q; 4]>) -> Vec<Segment> {
    spans
        .map(|[a, b, c, d]| Segment::cubic(pt(a), pt(b), pt(c), pt(d)))
        .collect()
}

/// The largest angle (degrees) between the normals either side of a knot line up the walls, at 21
/// places up each.
fn knot_crease(body: &Brep, walls: &[FaceId]) -> f64 {
    let mut worst = 0.0_f64;
    for &f in walls {
        let s = skin_of(body, f);
        let (u, v) = (s.knots(ParamAxis::U), s.knots(ParamAxis::V));
        let (first, last) = (u[0], u[u.len() - 1]);
        let mut inner: Vec<f64> = u
            .iter()
            .copied()
            .filter(|&k| k > first && k < last)
            .collect();
        inner.dedup();
        for k in inner {
            for i in 0..=20 {
                let at = v[0] + (v[v.len() - 1] - v[0]) * f64::from(i) / 20.0;
                let normal = |side| {
                    let j = s.jet::<1>([k, at], [side, Approach::Below]).unwrap();
                    let d = |i, k| Vec3::from_array(j.get(i, k).unwrap());
                    d(1, 0).cross(d(0, 1))
                };
                let (p, q) = (normal(Approach::Below), normal(Approach::Above));
                let angle = fmath::atan2(p.cross(q).length(), p.dot(q)).to_degrees();
                worst = worst.max(angle);
            }
        }
    }
    worst
}

/// The largest angle between the walls of a closed loft at their edges and knot lines.
fn crease(m: &Made<LoftFaces>) -> f64 {
    let edges = creases(&m.body, &m.faces.walls).into_iter().map(|c| c.1);
    edges.fold(knot_crease(&m.body, &m.faces.walls), f64::max)
}

/// solidcraft#17014: a circle and an ellipse, each one fitted spline of 12 points, are one wall
/// without a crease and one volume, whichever point the ellipse starts at. The volume is
/// solidcore's independent one, the ruled loft's by Simpson's rule on 20,000 points a section.
#[test]
fn a_spline_circle_to_a_spline_ellipse_is_one_smooth_wall_from_any_start() {
    for start in [0, 1, 3, 7] {
        let sections = [
            drawn(-30.0, fitted(&ROUND, 0)),
            drawn(30.0, fitted(&OVAL, start)),
        ];
        let m = made(&sections);
        assert_eq!(m.faces.walls.len(), 1, "start {start}");
        let worst = crease(&m);
        assert!(worst < 1e-3, "start {start}: {worst}");
        near(volume_of(&m.body), 54_635.92, 1e-6);
    }
}

/// A square and a spline ellipse have an edge at each corner of the square and nowhere else, and
/// one volume either way up.
#[test]
fn a_smooth_section_against_a_square_has_edges_at_its_corners_only() {
    let square = polygon(&[[-15.0, 5.0], [15.0, 5.0], [15.0, 35.0], [-15.0, 35.0]]);
    let oval = fitted(&OVAL, 3);
    let up = [plain(-30.0, square.clone()), drawn(30.0, oval.clone())];
    let down = [drawn(-30.0, oval), plain(30.0, square)];
    let volumes = [up, down].map(|s| {
        let m = made(&s);
        assert_eq!(m.faces.walls.len(), 4);
        volume_of(&m.body)
    });
    near(volumes[0], volumes[1], 1e-9);
}

/// An ellipse of four rational quarters between two splines. Its quarters' weights change at
/// different rates either side of their joints, which would crease the wall between the sections:
/// they are made stationary there, and there is no crease, the seam included.
#[test]
fn a_spline_an_ellipse_and_a_spline_are_one_smooth_wall() {
    let c = [0.0, 20.0];
    let at = |x: f64, y: f64| pt([c[0] + 18.0 * x, c[1] + 14.0 * y]);
    let quarter = |a: Q, b: Q| Segment::Ellipse {
        centre: pt(c),
        major: pt([18.0, 0.0]) - pt([0.0, 0.0]),
        ratio: 14.0 / 18.0,
        start: at(a[0], a[1]),
        end: at(b[0], b[1]),
        sense: Sense::Forward,
    };
    let ellipse = vec![
        quarter([0.0, -1.0], [1.0, 0.0]),
        quarter([1.0, 0.0], [0.0, 1.0]),
        quarter([0.0, 1.0], [-1.0, 0.0]),
        quarter([-1.0, 0.0], [0.0, -1.0]),
    ];
    let sections = [
        drawn(-30.0, fitted(&ROUND, 0)),
        drawn(0.0, ellipse),
        drawn(30.0, fitted(&OVAL, 0)),
    ];
    let m = made(&sections);
    assert_eq!(m.faces.walls.len(), 1);
    let worst = crease(&m);
    assert!(worst < 1e-3, "{worst}");
}

/// One cubic drawn in two pieces and a line, at two to four sections: of one shape at several
/// sizes, and of shapes that lean further over. The wall of the joined pieces is the walls the
/// pieces alone give, in volume.
#[test]
fn a_loft_through_joined_spans_is_the_body_its_spans_alone_give() {
    let section = |k: usize, [a, b, c, d]: [Q; 4]| {
        let mid = |p: Q, q: Q| [p[0] + (q[0] - p[0]) / 4.0, p[1] + (q[1] - p[1]) / 4.0];
        let (ab, bc, cd) = (mid(a, b), mid(b, c), mid(c, d));
        let (abc, bcd) = (mid(ab, bc), mid(bc, cd));
        let on = mid(abc, bcd);
        let mut s = cubics([[a, ab, abc, on], [on, bcd, cd, d]].into_iter());
        s.push(Segment::line(pt(d), pt(a)));
        plain(30.0 * k as f64, s)
    };
    let sized = |k: usize| {
        let by = 1.0 - 0.2 * k as f64;
        let p = [[20.0, 0.0], [20.0, 30.0], [-20.0, 30.0], [-20.0, 0.0]];
        section(k, p.map(|q| [q[0] * by, q[1] * by]))
    };
    let leaning = |k: usize| {
        let by = 4.0 * k as f64;
        section(
            k,
            [
                [20.0, 0.0],
                [20.0 + by, 30.0 - by],
                [-20.0 + by, 30.0],
                [-20.0, 0.0],
            ],
        )
    };
    let families: [&dyn Fn(usize) -> Section; 2] = [&sized, &leaning];
    for family in families {
        for count in 2..=4 {
            let alone: Vec<Section> = (0..count).map(family).collect();
            let joined: Vec<Section> = alone
                .iter()
                .map(|s| s.clone().with_joins(vec![false, true, false]))
                .collect();
            let (joined, alone) = (made(&joined), made(&alone));
            assert_eq!([joined.faces.walls.len(), alone.faces.walls.len()], [2, 3]);
            near(volume_of(&joined.body), volume_of(&alone.body), 1e-9);
        }
    }
}

const HULL_BOW: [[Q; 4]; 1] = [[
    [73.46852648625567, 1200.0],
    [55.963416745851866, -59.9165686106924],
    [49.436456481958885, -160.0],
    [0.0, -160.0],
]];
const HULL_MID: [[Q; 4]; 3] = [
    [
        [0.0, -598.2672636640214],
        [223.18523582208115, -598.267263663996],
        [446.3704716441623, -598.2672636639707],
        [677.7819068022229, -566.2054570569107],
    ],
    [
        [677.7819068022229, -566.2054570569107],
        [870.6172209512551, -539.488330718556],
        [1069.164726315147, -490.5078039259713],
        [1217.1323203107595, -396.47147747198653],
    ],
    [
        [1217.1323203107595, -396.47147747198653],
        [1649.999999999049, -121.37552342306236],
        [1649.9999999995246, 539.3122382884688],
        [1650.0, 1200.0],
    ],
];
const HULL_STERN: [[Q; 4]; 2] = [
    [
        [0.0, 0.0],
        [597.0850021228213, 1.7053025658242404e-10],
        [1194.1700042456423, 3.410605131648481e-10],
        [1403.0067277448377, 341.9896159153306],
    ],
    [
        [1403.0067277448377, 341.9896159153306],
        [1527.878325104152, 546.4785051492572],
        [1513.939162552076, 873.2392525746286],
        [1500.0, 1200.0],
    ],
];

/// solidcraft#17014's hull half: its three sections are one drawn spline each, of one, three and
/// two spans, and the sheet through them is one face without a crease.
#[test]
fn a_sheet_through_one_spline_a_section_is_one_smooth_face() {
    let station = |x: f64, spans: &[[Q; 4]]| {
        let joins = (0..spans.len()).map(|i| i > 0).collect::<Vec<_>>();
        Section::new(level(x), cubics(spans.iter().copied())).with_joins(joins)
    };
    let sections = [
        station(0.0, &HULL_BOW),
        station(5000.0, &HULL_MID),
        station(10000.0, &HULL_STERN),
    ];
    let m = loft_open(&sections, &[], &mut PlainCx::new().cx(&Document::default())).unwrap();
    clean(&m.body);
    let walls: Vec<FaceId> = m.faces.faces.iter().map(|f| f.face).collect();
    assert_eq!(walls.len(), 1);
    let worst = knot_crease(&m.body, &walls);
    assert!(worst < 1e-3, "{worst}");
}

/// The distinct inner knots of `walls`' skins, in both directions: the knot lines of a loft's
/// walls (SolidCraft's `knot_lines`).
fn knot_lines(body: &Brep, walls: &[FaceId]) -> usize {
    let distinct = |k: &[f64]| {
        let (first, last) = (k[0], k[k.len() - 1]);
        let mut inner: Vec<f64> = k
            .iter()
            .copied()
            .filter(|&x| x > first && x < last)
            .collect();
        inner.dedup();
        inner.len()
    };
    walls
        .iter()
        .map(|&f| {
            let s = skin_of(body, f);
            distinct(s.knots(ParamAxis::U)) + distinct(s.knots(ParamAxis::V))
        })
        .sum()
}

/// SolidCraft's `sections_alike_within_a_millionth_share_their_knots_and_build` (#17014's
/// review): half of a circle of radius 15 and half of one of radius 20 made a millionth flatter,
/// seven fit points each, one drawn spline a section. The first's chords are equal, the second's
/// equal to about 1e-7, so their joints fall some 7e-8 apart in parameter. Each joint is a simple
/// knot of its C2 spline; moved to the mean, each spline's speed ratio there is 1 within 5e-7,
/// inside the kernel's rule for sections that agree, so the column shares one knot at each of the
/// five inner fit points (full multiplicity, as the pin's), the loft is one face, and the skin
/// turns across them by no more than the pin's (1.5e-6 degrees there).
#[test]
fn sections_alike_within_a_millionth_share_their_knots() {
    let round: [Q; 7] = [
        [0.0, 5.0],
        [7.5, 7.009618943],
        [12.990381057, 12.5],
        [15.0, 20.0],
        [12.990381057, 27.5],
        [7.5, 32.990381057],
        [0.0, 35.0],
    ];
    let flatter: [Q; 7] = [
        [0.0, 2e-05],
        [10.0, 2.679509245],
        [17.320508076, 10.00001],
        [20.0, 20.0],
        [17.320508076, 29.99999],
        [10.0, 37.320490755],
        [0.0, 39.99998],
    ];
    let section = |z: f64, fit: &[Q]| {
        let points: Vec<Point2> = fit.iter().copied().map(pt).collect();
        let spans = fit_beziers(&points, Closure::Open).unwrap();
        let joins = (0..spans.len()).map(|i| i > 0).collect::<Vec<_>>();
        Section::new(
            level(z),
            cubics(spans.iter().map(|c| c.map(|p| [p.x, p.y]))),
        )
        .with_joins(joins)
    };
    let sections = [section(0.0, &round), section(60.0, &flatter)];
    let m = loft_open(&sections, &[], &mut PlainCx::new().cx(&Document::default())).unwrap();
    clean(&m.body);
    let walls: Vec<FaceId> = m.faces.faces.iter().map(|f| f.face).collect();
    assert_eq!(walls.len(), 1);
    assert_eq!(knot_lines(&m.body, &walls), 5);
    let worst = knot_crease(&m.body, &walls);
    assert!(worst < 1e-4, "{worst}");
}

/// solidcraft#17014's hull half held to two rails, one through the start of each matched
/// section and one through its end (the keel and the deck line the application draws): the
/// sheet through the three drawn splines is one face, and it goes through the rails, which it
/// is proved to within the tolerance asked, and through the sections' ends. The three sections
/// are one run each, so a rail meets each on its run's end, and the sheet stays one face
/// without a crease.
#[test]
fn a_sheet_through_one_spline_a_section_follows_two_rails_on_its_runs() {
    let station = |x: f64, spans: &[[Q; 4]]| {
        let joins = (0..spans.len()).map(|i| i > 0).collect::<Vec<_>>();
        let section = Section::new(level(x), cubics(spans.iter().copied())).with_joins(joins);
        OpenSection::Flat(section)
    };
    let given = [
        station(0.0, &HULL_BOW),
        station(5000.0, &HULL_MID),
        station(10000.0, &HULL_STERN),
    ];
    let mut cx = PlainCx::new();
    let sections = open_space_curves(&given, &cx.cx(&Document::default())).unwrap();
    // The rails: the cubic through each matched section's start, and through its end.
    let end = |first: bool| -> Vec<[f64; 3]> {
        sections
            .iter()
            .map(|s| {
                let u = if first {
                    s.curve.knots()[0]
                } else {
                    s.curve.knots()[s.curve.knots().len() - 1]
                };
                s.curve.point(u, Approach::Above).unwrap()
            })
            .collect()
    };
    let rail = |points: &[[f64; 3]]| {
        let t = parameters(points, Param::ChordLength).unwrap();
        interpolate(points, &t, 2, &End::Point, &End::Point)
            .unwrap()
            .into_curve()
            .unwrap()
    };
    let (keel, deck) = (end(true), end(false));
    let rails = [rail(&keel), rail(&deck)];
    let tol = 1e-3;
    let m = loft_rails_space(
        &sections,
        &rails,
        RailFit::Scale,
        Accuracy::new(Length::from_mm(tol)).unwrap(),
        SpaceEnds::Open,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    clean(&m.body);
    let SpaceSkin::Sheet(face) = m.faces.skin else {
        panic!("not a sheet: {:?}", m.faces.skin);
    };
    assert_eq!(m.body.faces().count(), 1);
    // Every span of the loft is proved within the tolerance asked.
    let cert = &m.faces.certificate;
    assert_eq!(cert.spans.len(), 2 * (cert.wires - 1));
    for s in &cert.spans {
        let scx_surface::certificate::SpanBound::Bounded(b) = s.bound else {
            panic!("unbounded span {:?}", s.wires);
        };
        assert!(
            b.mm() <= tol,
            "rail {} span {:?}: {}",
            s.rail,
            s.wires,
            b.mm()
        );
    }
    // The sections' ends, which both rails pass through, lie on the sheet, and so do the rails
    // between them to within what the pin's own test holds its rails to (0.05).
    let surface = m.body.face(face).unwrap().surface();
    let off = |p: [f64; 3]| {
        surface
            .invert(
                Point3::from_array(p),
                None,
                None,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .foot()
            .distance
    };
    for p in keel.iter().chain(&deck) {
        assert!(off(*p) < 1e-3, "{p:?}: {}", off(*p));
    }
    for r in &rails {
        let (lo, hi) = (r.knots()[0], r.knots()[r.knots().len() - 1]);
        for i in 0..=20 {
            let u = lo + (hi - lo) * f64::from(i) / 20.0;
            let p = r.point(u, Approach::Above).unwrap();
            assert!(off(p) < 0.05, "{p:?}: {}", off(p));
        }
    }
    assert!(knot_crease(&m.body, &[face]) < 1e-3);
}

/// A connector inside a side of two squares drawn each side apart, the top one turned so the
/// sides are skew: the connector's cut of each side ends the walls there, and the two walls
/// either side meet tangent along it, as the side is one straight line in each section (the
/// pin's `smooth_joints` matches this joint too). Left unmatched, with each section's pieces
/// kept on their own parameter, the walls meet at up to 13 degrees. The corners stay creased.
#[test]
fn walls_either_side_of_a_connector_inside_skew_sides_meet_tangent() {
    skew_squares_with_a_connector([Some(&[false; 4]), Some(&[false; 4])]);
}

/// [`walls_either_side_of_a_connector_inside_skew_sides_meet_tangent`] with no joins given: a
/// section that does not say which segments are one curve has each drawn on its own, so the loft
/// is the one with its joins all `false`, the walls either side of the connector tangent, not
/// creased (12.0 degrees, PF5353), and the volume the same to the last bit.
#[test]
fn a_connector_inside_skew_sides_with_no_joins_given_is_the_loft_with_none_joined() {
    let none: &[bool] = &[false; 4];
    let unsaid = volume_of(&skew_squares_with_a_connector([None, None]).body);
    let apart = volume_of(&skew_squares_with_a_connector([Some(none), Some(none)]).body);
    let mixed = volume_of(&skew_squares_with_a_connector([Some(none), None]).body);
    assert_eq!(unsaid.to_bits(), apart.to_bits(), "{unsaid} {apart}");
    assert_eq!(unsaid.to_bits(), mixed.to_bits(), "{unsaid} {mixed}");
    // the pin's app (`loft_with_rails_joined`, joins all `false`, 8bab5bcad1): 248252.44887699146
    near(unsaid, 248_252.448_876_991_46, 1e-9);
}

/// A rail along the skew squares' side 0 pairs the sections alike with no joins given, with
/// them all `false`, and with them given on one section only (PF5353: the 1-2 rail pairing
/// applies whether joins are given or not).
#[test]
fn a_rail_pairs_skew_squares_alike_with_or_without_joins() {
    let turned = |h: f64, by: f64| {
        let (c, s) = (fmath::cos(by), fmath::sin(by));
        let turn = |[x, y]: Q| [c * x - s * y, s * x + c * y];
        polygon(&[[h, -h], [h, h], [-h, h], [-h, -h]].map(turn))
    };
    let (c, s) = (fmath::cos(0.5), fmath::sin(0.5));
    let rail = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![
            [50.0, 10.0, 0.0],
            [30.0 * c - 6.0 * s, 30.0 * s + 6.0 * c, 40.0],
        ],
        None,
    )
    .unwrap();
    let none: &[bool] = &[false; 4];
    let with = |joins: [Option<&[bool]>; 2]| {
        let section = |k: usize, z: f64, segments: Vec<Segment>| match joins[k] {
            Some(j) => plain(z, segments).with_joins(j.to_vec()),
            None => plain(z, segments),
        };
        let given = [
            section(0, 0.0, turned(50.0, 0.0)),
            section(1, 40.0, turned(30.0, 0.5)),
        ];
        let m = loft_rails(
            &given,
            &Loft::new(LoftRules::as_saved()),
            core::slice::from_ref(&rail),
            RailFit::Scale,
            Accuracy::new(Length::from_mm(1e-3)).unwrap(),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap();
        clean(&m.body);
        volume_of(&m.body)
    };
    let unsaid = with([None, None]);
    for joins in [[Some(none), Some(none)], [None, Some(none)]] {
        let got = with(joins);
        assert_eq!(unsaid.to_bits(), got.to_bits(), "{unsaid} {got}");
    }
}

/// Two squares drawn 40 apart, the top one (half side 30) turned 0.5 rad so the sides are skew,
/// with a connector at 0.3 / 0.6 of side 0, each section's segments joined as `joins` says
/// (none given: `None`). Checks the walls either side of the connector meet tangent and the
/// corners stay creased.
fn skew_squares_with_a_connector(joins: [Option<&[bool]>; 2]) -> Made<LoftFaces> {
    let turned = |h: f64, by: f64| {
        let (c, s) = (fmath::cos(by), fmath::sin(by));
        let turn = |[x, y]: Q| [c * x - s * y, s * x + c * y];
        polygon(&[[h, -h], [h, h], [-h, h], [-h, -h]].map(turn))
    };
    let section = |k: usize, z: f64, segments: Vec<Segment>| match joins[k] {
        Some(j) => plain(z, segments).with_joins(j.to_vec()),
        None => plain(z, segments),
    };
    let given = [
        section(0, 0.0, turned(50.0, 0.0)),
        section(1, 40.0, turned(30.0, 0.5)),
    ];
    let on = |segment, fraction| SectionPoint { segment, fraction };
    let how = Loft::new(LoftRules::as_saved()).with_connectors(vec![vec![on(0, 0.3), on(0, 0.6)]]);
    let m = loft(&given, &how, &mut PlainCx::new().cx(&Document::default())).unwrap();
    clean(&m.body);
    assert_eq!(m.faces.walls.len(), 5);
    // Per edge between walls, the largest angle up it (degrees).
    let worst: Vec<f64> = creases(&m.body, &m.faces.walls)
        .chunks(21)
        .map(|c| c.iter().map(|x| x.1).fold(0.0, f64::max))
        .collect();
    // The joint's matching is exact reparametrisation: what is left is rounding.
    assert_eq!(worst.iter().filter(|&&a| a < 1e-9).count(), 1, "{worst:?}");
    assert_eq!(worst.iter().filter(|&&a| a > 45.0).count(), 4, "{worst:?}");
    m
}

/// PF8088: closed sections of curves that end at none of their control points, given as pieces: two
/// halves of the closed curve `(t - t^2, t (1 - t) (1 - 2 t))` on knots past their ends, and the
/// same on their end knots. Each run's curve is the drawn one.
#[test]
fn runs_of_pieces_that_end_at_no_control_point_are_the_drawn_curves() {
    let at = |t: f64| [t - t * t, t * (1.0 - t) * (1.0 - 2.0 * t), 0.0];
    // The blossom of `at`, y being t - 3 t^2 + 2 t^3.
    let polar = |a: f64, b: f64, c: f64| {
        let (one, two) = ((a + b + c) / 3.0, (a * b + b * c + c * a) / 3.0);
        [one - two, one - 3.0 * two + 2.0 * a * b * c, 0.0]
    };
    let piece = |[a, b]: [f64; 2], past: f64| {
        let k = [-3.0, -2.0, -1.0, 0.0].map(|i| a + i * past);
        let l = [0.0, 1.0, 2.0, 3.0].map(|i| b + i * past);
        let knots = [k, l].concat();
        let points = (1..5)
            .map(|i| polar(knots[i], knots[i + 1], knots[i + 2]))
            .collect();
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap()
    };
    for past in [0.25, 0.0] {
        let halves = [[0.0, 0.5], [0.5, 1.0]];
        for joins in [vec![false, false], vec![false, true]] {
            let one = joins[1];
            let section = RunSection {
                pieces: halves.map(|h| piece(h, past)).to_vec(),
                joins,
            };
            let runs = section_runs(&[section], true, 1e-9).unwrap();
            assert_eq!(runs[0].len(), if one { 1 } else { 2 });
            for (j, run) in runs[0].iter().enumerate() {
                assert!(run.curve.knot_vector().is_clamped());
                for i in 0..=8 {
                    let u = f64::from(i) / 8.0;
                    let t = if one { u } else { (j as f64 + u) / 2.0 };
                    let p = Point3::from_array(run.curve.point(u, Approach::Below).unwrap());
                    let off = p.distance(Point3::from_array(at(t)));
                    assert!(off < 1e-14, "past {past}, run {j} at {u}: {off} off");
                }
            }
        }
    }
}
